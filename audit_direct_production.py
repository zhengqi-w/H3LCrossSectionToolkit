"""Read-only LHC25 both audit. Prints JSON to stdout; never runs production.

baseline BASE checks the frozen nominal extraction, without reporting Data best.
trees DIR reads only ROOT metadata and first/last rows (not a payload checksum).
direct BASE TEMPLATES DIR checks native direct_scan artifacts. H_f is the
ptWeight-weighted two-body endpoint density per produced primary, binned in
generated charge, pT, radius and ct, not the old integrated absorption hazard.
Train / injection / independent 1x reference use disjoint chunks, 8 blocks
each. Check both unshifted chi2 and the frozen 1x anchor; do not use Data best.
The direct command accepts --estimator direct|log-slope and --scope
software-preflight|artifacts-only; neither verifies on-host ROOT production.
material-template ARCHIVE [--require-pin-evidence] checks only material axes,
pooling, count conservation and recorded evidence, not raw ROOT or scan output.
Exit 0 = requested checks passed; 2 = incomplete or inconclusive; 1 = inconsistent.
"""

import argparse
import csv
import hashlib
import json
import math
import sys
import zipfile
from collections import Counter
from pathlib import Path
from statistics import NormalDist

import numpy as np


NOMINAL_MANIFEST = "af8fa15eb4470f05e91b6256c27e9520cb5071f5608ebc46448232ffd7106a81"
NOMINAL_LEDGER = "7bb4c0ff8252a01d48a96f849f44973fcf9082704dbf3e6ba14677c05f8ad103"
TRANSPORT_MANIFEST = "f0a8cf8b20d4ed2628ec194fcec664a60f39c71a46cc0c3f54a335c1454bcf1f"
SOURCE_LIST = "3a24ef3be08b6be5be178725d25b0e49130d59a8ba847756dca72cb6bad2d9e8"
T0 = 263.2
INJECT = (.25, .5, .75, 1., 1.25, 1.5, 4., 8.)


class Incomplete(Exception):
    pass


class OutOfScope(Exception):
    pass


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_json(p):
    return json.loads(p.read_bytes())


def moments_fingerprint(a):
    # Round sumw and sumw2 to 0.001 only for cross-platform reduction order.
    return hashlib.sha256(np.rint(a*1000).astype("<i8").tobytes()).hexdigest()


def anchor(axis, value):
    require(axis.ndim == 1 and np.isfinite(axis).all() and (axis > 0).all()
            and (np.diff(axis) > 0).all(), "invalid scan axis")
    idx = np.flatnonzero(axis == value)
    require(len(idx) == 1 and 0 < idx[0] < len(axis)-1, f"missing or boundary anchor {value}")
    return int(idx[0])


def raw_profile(moments, groups, y, e):
    from scipy.optimize import minimize_scalar

    mu, var = np.asarray(moments).T
    groups, y, e = map(np.asarray, (groups, y, e))
    total = 0.
    for g in np.unique(groups):
        ix = groups == g
        m, v, n, s = mu[ix], var[ix], y[ix], e[ix]

        def loss(a):
            return np.sum((n-a*m)**2 / (s**2+a*a*v))

        # Each term has its minimum at n/m and increases above max(n/m).
        opt = minimize_scalar(loss, bounds=(0, 2*max(n/m)), method="bounded",
                              options={"xatol": 1e-13})
        require(opt.success and opt.x > 0, "independent amplitude profiling failed")
        total += opt.fun
    return total


def baseline(base):
    pre, work = base / "preparation", base / "work"
    manifest = pre / "run.json"
    ledger = work / "grid_status.csv"
    with ledger.open(newline="") as f:
        rows = list(csv.DictReader(f))
    run = read_json(manifest)
    summary = read_json(work / "Scan/summary.json")
    cells = run["cells"]
    require(len(cells) == len(rows) == 480, "cell inventory changed")
    accepted, yields, errors, post = [], [], [], 0
    probes = {(1., T0): [], (1.5, 280.): []}
    reco_pt = sorted({(c["pt_lo"], c["pt_hi"]) for c in cells})
    groups = []
    for i, (c, row) in enumerate(zip(cells, rows)):
        key = c["key"]
        ok = row["status"] == "accepted"
        require(c["cell_id"] == i == int(row["cell_id"]) and row["key"] == key
                and row["in_scan"] == str(ok), f"cell identity/mask: {i}")
        if not ok:
            require(all(row[k] == "" for k in ("Nraw", "Nraw_stat")), f"nonblank failed yield: {i}")
        if not c["eligible"]:
            require(not ok and row["status"].startswith("empty_"), f"empty status: {i}")
            continue
        rec = read_json(pre / "Records" / (key + ".json"))
        require(rec["status"] == row["status"], f"terminal record: {i}")
        if not ok:
            continue
        y, e = float(row["Nraw"]), float(row["Nraw_stat"])
        require(np.isfinite([y, e]).all() and min(y, e) > 0
                and np.allclose([y, e], [rec["raw"], rec["raw_err"]], rtol=1e-12, atol=0)
                and all(rec[k] is True for k in ("data_fit_reliable", "mc_fit_reliable")),
                f"accepted yield/QA: {i}")
        with np.load(pre / "Records" / (key + ".npz"), allow_pickle=False) as z:
            h, ct, period = (z[k] for k in ("h", "ct", "period"))
            require(h.shape == ct.shape == period.shape == (rec["post_mc"],)
                    and h.size > 0 and np.isfinite(h).all() and (h >= 0).all()
                    and np.isfinite(ct).all() and (ct >= 0).all() and (period == 0).all(),
                    f"post-WP response: {i}")
            post += h.size
            for (factor, tau), moments in probes.items():
                w = np.exp(-(factor-1)*h - (1/tau-1/T0)*ct/.0299792458)
                moments.append((w.sum(), (w*w).sum()))
        accepted.append(i)
        groups.append(reco_pt.index((c["pt_lo"], c["pt_hi"])))
        yields.append(y)
        errors.append(e)
    require(digest(manifest) == NOMINAL_MANIFEST and digest(ledger) == NOMINAL_LEDGER,
            "not the frozen nominal manifest/ledger")
    counts = dict(Counter(r["status"] for r in rows))
    require(counts == summary["status_counts"] and summary["cells"] == len(accepted)
            and summary["events"] == [9288773345] and summary["generated"] == [2010204]
            and np.allclose(summary["period_mc_row_weights"], [1/2010204], rtol=1e-12, atol=0),
            "normalization/status summary")
    with np.load(work / "Scan/scan.npz", allow_pickle=False) as z:
        f, t = z["fraction"], z["tau_ps"]
        s = run["config"]["scan"]
        for x, spec, ref in ((f, s["fraction"], 1.), (t, s["lifetime_ps"], T0)):
            lo, hi, step = spec
            require(np.array_equal(x, np.unique(np.r_[np.arange(lo, hi, step), hi, ref])),
                    "nominal axis shift")
        a = z["asimov"]
        require(a.shape == (len(t), len(f)) and np.isfinite(a).all() and (a >= 0).all()
                and a[anchor(t, T0), anchor(f, 1.)] <= 1e-8
                and (a <= 1e-8).sum() == 1, "absolute nominal Asimov anchor")
        for name, values in (("cell_id", accepted), ("group", groups), ("raw", yields), ("raw_err", errors)):
            require(z[name].shape == (len(accepted),)
                    and np.allclose(z[name], values, rtol=1e-12, atol=0), f"nominal scan {name}")
        chi = z["chi2"]
        require(chi.shape == a.shape and np.isfinite(chi).all() and (chi >= 0).all()
                and z["delta_chi2"].shape == chi.shape
                and np.allclose(z["delta_chi2"], chi-chi.min(), rtol=1e-12, atol=1e-9),
                "inconsistent raw and delta scan")
        for (factor, tau), moments in probes.items():
            # The common single-period weight cancels in the profiled amplitude.
            require(np.isclose(chi[anchor(t, tau), anchor(f, factor)],
                               raw_profile(moments, groups, yields, errors), rtol=1e-8, atol=1e-8),
                    f"absolute scan offset at ({factor},{tau})")
    return dict(level="nominal_structure_and_asimov", counts=counts, post_wp_rows=post,
                events=summary["events"][0], generated=summary["generated"][0])


def trees(directory):
    import uproot

    p = directory / "pt_weight_manifest.json"
    if not p.is_file():
        raise Incomplete(f"manifest missing; {len(list(directory.glob('*.root')))}/32 visible ROOT files")
    manifest = read_json(p)
    require(digest(p) == TRANSPORT_MANIFEST, "not the frozen LHC25 transport manifest")
    pending = []
    for label, item in manifest["factors"].items():
        path = directory / Path(item["path"]).name
        if not path.is_file():
            pending.append(label)
            continue
        with uproot.open(path) as root:
            meta = json.loads(str(root["production_chunk_index_json"]))
            weight = json.loads(str(root["pt_weight_provenance_json"]))
            t = root["hypertritoncandidates"]
            require(t.num_entries == meta["entries"] == item["entries"]
                    and meta["factor"] == weight["factor"] == float(label)
                    and meta["signature"] == weight["index_signature"] == item["index_signature"],
                    f"tree identity at {label}")
            fields = ["pdg", "pt", "eta", "event", "track", "endReason", "isAbsorbed",
                      "isTwoBody", "isDecay", "isCensored", "properTimePs", "ptWeight",
                      "startX", "startY", "endX", "endY"]
            require(set(fields) <= set(t.keys()), f"missing truth branches at {label}")
            chunks = meta["chunks"]
            ids = [c["generation_seed"] for c in chunks]
            require(ids == list(range(9100001, 9100311))
                    and all(c["batch"] == i and c["entries"] == c["stop_entry"]-c["first_entry"]
                            for i, c in enumerate(chunks, 1))
                    and [0]+[c["stop_entry"] for c in chunks] ==
                    [c["first_entry"] for c in chunks]+[t.num_entries], f"chunk partition at {label}")
            for index in (0, t.num_entries-1):
                a = t.arrays(fields, entry_start=index, entry_stop=index+1, library="np")
                require(len(a["ptWeight"]) == 1 and 0 <= a["ptWeight"][0] <= 1.000001,
                        f"invalid endpoint ptWeight at {label}")
    if pending:
        raise Incomplete(f"missing factors: {', '.join(pending)}")
    return dict(level="header_and_endpoint_probe_only", factors=32, chunks_per_factor=310)


def same(actual, expected, name, tol=1e-8):
    actual, expected = np.asarray(actual, float), np.asarray(expected, float)
    require(actual.shape == expected.shape and not np.isinf(actual).any()
            and not np.isinf(expected).any()
            and np.allclose(actual, expected, rtol=1e-9, atol=tol, equal_nan=True), name)


def jk_error(replicates):
    a = np.asarray(replicates)
    require(len(a) == 8, "missing jackknife deletion")
    return np.sqrt(7/8 * np.sum((a-a.mean(axis=0))**2, axis=0))


def material_map(training):
    """448 raw atoms. Only training moments may determine these groups."""
    m = training.reshape(32,2,14,16,2)
    result = np.empty((14,16,2), dtype=int)
    group = 0
    for qp in range(14):
        def enough(lo, hi, half=slice(None)):
            s,v = m[:,:,qp,lo:hi,half].reshape(32,2,-1).sum(axis=-1).T
            return bool(np.all((v>0) & (s*s>=80*v)))

        # Full-ct tail intervals, measured inward from 120 cm. Attach a leftover
        # inner fragment to its adjacent tail interval, never across 20 cm.
        tail, right = [], 16
        while right > 12:
            left = next((l for l in range(right-1,11,-1) if enough(l,right)), None)
            if left is None:
                if tail:
                    tail[-1] = (12,tail[-1][1])
                else:
                    tail.append((12,right))
                break
            tail.append((left,right))
            right = left
        for lo,hi in [(r,r+1) for r in range(12)] + tail[::-1]:
            result[qp,lo:hi] = group
            group += 1
            if hi == lo+1 and all(enough(lo,hi,h) for h in (0,1)):
                result[qp,lo,1] = group
                group += 1
    return result.ravel()


def pin_gate(evidence, requested):
    if evidence.shape != (32,3):
        raise Incomplete("need ordered absorption evidence for every factor")
    total,inner,rmin = evidence.T
    require(np.isfinite(evidence[:,:2]).all() and (total >= inner).all() and (inner >= 0).all()
            and np.array_equal(evidence[:,:2], np.floor(evidence[:,:2]))
            and ((rmin >= 0) & np.where(total>0,np.isfinite(rmin),np.isposinf(rmin))).all()
            and np.array_equal(inner>0,rmin<=1.5), "inconsistent absorption counts/minimum radius")
    if requested and (inner>0).any():
        raise ValueError("inner pin vetoed: observed absorption at or below 1.5 cm")
    if requested and (total==0).any():
        raise Incomplete("inner pin lacks positive absorption evidence at every factor")
    return bool((total>0).all() and (inner==0).all())


def material_template(path, require_pin=False):
    with np.load(path,allow_pickle=False) as z:
        pt = np.array([1,2,3,4,5,6,8,10])
        radius = [0,1.5,2.1,3,4,5,6,8,10,12.5,15,17.5,20,25,30,35,120]
        anchors = [.75,1.8,2.55,3.5,4.5,5.5,7,9,11.25,13.75,16.25,18.75,22.5,27.5,32.5,42]
        split = 2.99131*np.array(anchors)[None,:]/((pt[:-1]+pt[1:])/2)[:,None]
        require(str(z["schema"]) == "hyperdir_material_v1" and np.array_equal(z["factors"],np.arange(1,33)/4)
                and np.array_equal(z["radius"],radius) and np.array_equal(z["pt"],pt)
                and np.array_equal(z["ct_split"],split) and float(z["planning_target"]) == 80,
                "not the frozen material schema")
        files = json.loads(str(z["files"]))
        require(str(z["manifest_sha256"]) == TRANSPORT_MANIFEST
                and hashlib.sha256("".join(x["sha256"] for x in files).encode()).hexdigest() == SOURCE_LIST,
                "unrecognized transport input inventory")
        axes = json.loads(str(z["axes_json"]))
        require(axes["fold"] == ["training","injection","reference"] and axes["moment"] == ["sumw","sumw2"]
                and axes["surviving"] == ["f","moment","fold","block","truth_bin"], "material fold/moment labels")
        chunks = z["chunks"]
        k = np.arange(310)
        expected = np.column_stack((20000*k,20000*(k+1),1000*k,np.full(310,1000),9100001+k))
        require(chunks.shape == (32,310,6) and (chunks[:,:,:5] == expected).all()
                and sum(len(np.unique(a)) for a in chunks[:,:,5].T) == len(np.unique(chunks[:,:,5])),
                "missing or overlapping material chunk cohort")
        p,e,n,c = (z[k] for k in ("production","surviving","endpoint_entries","counts"))
        if p.shape != (32,2,3,8,14) or e.shape != (32,2,3,8,448) or n.shape != (32,3,448) or c.shape != (32,4):
            raise Incomplete("missing material factor/fold/block/atom")
        require(all(np.isfinite(x).all() and (x>=0).all() for x in (p,e,n,c))
                and n.dtype.kind in "iu" and np.all(c[:,0] == 6200000)
                and (c[:,1:]<=c[:,:-1]).all() and np.array_equal(n.sum(axis=(1,2)),c[:,2]-c[:,3])
                and np.array_equal(n>0,e[:,0].sum(axis=2)>0), "material endpoint accounting")
        if any((x.sum(axis=-1) == 0).any() for x in (p,e)):
            raise Incomplete("empty material fold/block")
        require(np.allclose(p,p[3],rtol=1e-12,atol=0)
                and moments_fingerprint(p[3]) == "5849b89847355a32e37e93243759bef288717b89bceb30097839d27c6e9dc884",
                "changed weighted production cohort")
        mapping = material_map(e[:,:,0].sum(axis=2))
        require(z["atom_group"].dtype.kind in "iu" and np.array_equal(mapping,z["atom_group"]),
                "material map differs from training-only pooling")
        evidence = z["absorption_audit"]
        permit = pin_gate(evidence,require_pin)
        require((evidence[:,0]<=c[:,0]).all(), "more absorbed particles than primaries")
    return dict(level="template_only_not_scan_or_source_tree_validation",schema="hyperdir_material_v1",
                atoms=len(mapping),groups=int(mapping.max()+1),template_sha256=digest(path),
                inner_pin_permitted_by_archive=permit,inner_pin_application_checked=False)


def transfers(prod, end, estimator, frozen=None, drop=None):
    keep = [b for b in range(8) if b != drop]
    pr = np.repeat(prod.take(keep,axis=3).sum(axis=3), 12, axis=-1)
    ep = end.take(keep,axis=3).sum(axis=3)
    with np.errstate(divide="ignore", invalid="ignore"):
        density = ep[:,0] / pr[:,0]
        ne = ep[:,0]**2 / ep[:,1]
        limit = 20 if drop is None else 1
        sup = (ne >= limit) & (pr[:,0]**2 / pr[:,1] >= limit)
        raw, test = [np.where(sup[:,s] & sup[3,r], density[:,s]/density[3,r], np.nan)
                     for s,r in ((0,0),(1,2))]
    current = [np.isfinite(raw), np.isfinite(test)]
    if frozen is None:
        frozen = current
    raw[~frozen[0]], test[~frozen[1]] = np.nan, np.nan
    train = raw.copy()
    slopes = np.full(raw.shape[1], np.nan)
    if estimator == "log-slope":
        x = np.arange(1,33)/4 - 1
        train[:] = np.nan
        for b in range(len(slopes)):
            used = frozen[0][:,b] & (x != 0)
            if np.isfinite(raw[3,b]):
                train[3,b] = 1.
            if not ((x[used]<0).any() and (x[used]>0).any() and np.isfinite(raw[3,b])
                    and np.isfinite(raw[used,b]).all()):
                continue
            # Explicit GLS inverse action; shared 1x denominator is not diagonal noise.
            cov = np.diag(1/ne[used,0,b]) + 1/ne[3,0,b]
            w = np.linalg.solve(cov, x[used])
            slopes[b] = w @ np.log(raw[used,b]) / (w @ x[used])
            train[used,b] = np.exp(x[used]*slopes[b])
    return train, test, raw, slopes, frozen


def independent_response(base, active, tau, ct_split, reco_only=False):
    """Recover truth bins for ordered post-WP ct records without rerunning a BDT."""
    import uproot
    from scipy.sparse import csr_matrix

    first, second, columns, row_ids = [], [], [], []
    occ = np.zeros((len(active),168), dtype=int)
    pt_edges, r_edges = [1,2,3,4,5,6,8,10], [0,1.8,3,5,10,20,120]
    for i, row in enumerate(active):
        key = row["key"]
        fields = ["fGenCt","fGenPt","fGenDecRad"]
        flags = ["fIsReco","fIsTwoBodyDecay","fIsSurvEvSel","fIsRecoMCCollision"]
        with uproot.open(base/"preparation/SnapshotsData"/("mc_"+key+".root")) as f:
            a = f["O2mchypcands"].arrays(fields + (flags+["fMassH3L"] if reco_only else []),library="np")
        if reco_only:
            idx = np.logical_and.reduce([a[k].astype(bool) for k in flags])
            idx &= (a["fMassH3L"] >= 2.96) & (a["fMassH3L"] <= 3.04)
            ct = a["fGenCt"][idx].astype(float)
        else:
            with np.load(base/"preparation/Records"/(key+".npz")) as rec:
                ct = rec["ct"]
            order = np.argsort(a["fGenCt"])
            x = a["fGenCt"][order]
            lo, hi = np.searchsorted(x,ct), np.searchsorted(x,ct,side="right")
            require((lo < hi).all(), "post-WP record missing from "+key)
            for l,h in zip(lo[hi-lo>1], hi[hi-lo>1]):
                require(all(np.ptp(a[k][order[l:h]]) == 0 for k in ("fGenPt","fGenDecRad")),
                        "ambiguous post-WP truth-bin match: "+key)
            idx = order[lo]
        signed_pt, rad = (a[k][idx] for k in ("fGenPt","fGenDecRad"))
        p = np.digitize(abs(signed_pt),pt_edges)-1
        r = np.digitize(rad,r_edges)-1
        require(((p>=0)&(p<7)&(r>=0)&(r<6)).all(), "unsupported selected row: "+key)
        b = (((signed_pt<0)*7+p)*6+r)*2+(ct>=ct_split[p,r])
        unique, pos = np.unique(b,return_inverse=True)
        occ[i] = np.bincount(b,minlength=168)
        for t,v in enumerate(tau):
            u = np.exp((1/T0-1/v)*ct/.0299792458)
            first.append(np.bincount(pos,u))
            second.append(np.bincount(pos,u**2))
            columns.append(unique)
            row_ids.append(np.full(len(unique),t*len(active)+i))
    index = (np.concatenate(row_ids),np.concatenate(columns))
    mats = [csr_matrix((np.concatenate(vals),index),shape=(len(active)*len(tau),168))
            for vals in (first,second)]

    def fold(ratio):
        require(not (occ @ (~np.isfinite(ratio)).astype(int).T).any(),
                "unsupported occupied truth bin in deletion/response")
        w = np.nan_to_num(ratio,nan=0.)
        return tuple((mat @ (w**power).T).reshape(len(tau),len(active),len(w)).transpose(0,2,1)
                     for power,mat in enumerate(mats,1))
    return occ, fold


def whole_surface(mu, var, sample, err, groups):
    """Independent profiled absolute statistic at every (tau,f); no grid recentering."""
    chi = np.zeros(mu.shape[:2])
    for g in np.unique(groups):
        take = groups == g
        m, v, n, e2 = mu[...,take], var[...,take], sample[take], err[take]**2
        # Bracket the stationary amplitude by the smallest/largest cellwise n/m.
        lo, hi = (n/m).min(axis=-1), (n/m).max(axis=-1)
        for _ in range(40):
            a = (lo+hi)/2
            av = a[...,None]
            grad = ((av*m-n)*(m*e2+av*v*n)/(e2+av**2*v)**2).sum(axis=-1)
            lo, hi = np.where(grad<0,a,lo), np.where(grad>=0,a,hi)
        av = ((lo+hi)/2)[...,None]
        chi += ((n-av*m)**2/(e2+av**2*v)).sum(axis=-1)
    return chi


def contrast(surface):
    profile = surface.min(axis=0)
    return profile-profile[3]


def check_pair(record,f,t,ti,fi,*surfaces):
    for name,chi in zip(("direct","log-slope"),surfaces):
        item = record[name]
        i,j = np.unravel_index(chi.argmin(),chi.shape)
        p = chi.min(axis=0)
        require(item["status"] == "complete" and item["injected_f"] == f[fi]
                and item["injected_tau_ps"] == t[ti] and item["best_f"] == f[j]
                and item["best_tau_ps"] == t[i] and item["best_f_tau_fixed"] == f[chi[ti].argmin()]
                and item["f_on_edge"] == (j in (0,len(f)-1))
                and item["tau_on_edge"] == (i in (0,len(t)-1)), "paired MC recovery: "+name)
        same([item["delta_at_injected_f"],item["delta_at_true_pair"],item["chi2_1x_minus_injected_f"]],
             [p[fi]-chi.min(),chi[ti,fi]-chi.min(),p[3]-p[fi]], "paired MC penalties: "+name)


def shape_rms(model, held, groups):
    m,h = (np.log(x/x[3]) for x in (model,held))
    for g in np.unique(groups):
        keep = groups == g
        m[:,keep] -= m[:,keep].mean(axis=1)[:,None]
        h[:,keep] -= h[:,keep].mean(axis=1)[:,None]
    return np.array([np.sqrt(np.mean(v*v,axis=1)) for v in (m,h,m-h)])


def audit_errors(prod,end,estimator,masks,fold,z,g,y,err,expected,scale,i,f,summary,pair):
    result = {"missing_published_fields":[], "paired_blocks":8}
    ordered = {k:[] for k in ("ratio_train","ratio_injection","injected_y","log_slope")}
    obs, exp, joint_exp, paired_exp, shapes, near = [], [], [], [], [], []
    idx = [0,1,2,4,5]  # 0.25, 0.5, 0.75, 1.25, 1.5
    for block in range(8):
        tr,te,raw,beta,_ = transfers(prod,end,estimator,masks,block)
        m,v = fold(tr)
        h = fold(te)[0][i]
        for k,value in zip(ordered,(tr,te,scale*h,beta)):
            ordered[k].append(value)
        obs.append(contrast(whole_surface(m,v,y,err,g)))
        expected_surface = whole_surface(m,v,expected,err,g)
        exp.append(contrast(expected_surface))
        joint_exp.append(expected_surface-expected_surface[i,3])
        if pair is not None:
            dm,dv = fold(raw)
            paired_exp.append(contrast(whole_surface(dm,dv,expected,err,g)))
            shapes.append([shape_rms(dm[i],h,g),shape_rms(m[i],h,g)])
            block_contrasts = []
            for fi in idx:
                q = [3,fi]
                samples = [whole_surface(mm[:,q],vv[:,q],scale*h[fi],err,g).min(axis=0)
                           for mm,vv in ((dm,dv),(m,v))]
                block_contrasts.append([a[0]-a[1] for a in samples])
            near.append(block_contrasts)
    for k,values in ordered.items():
        if k != "log_slope" or pair is not None:
            same(z[k+"_jk_se"],jk_error(values),"independent paired-deletion SE: "+k)
    for key,reps,entry in (("profile_minus_1x_jk",obs,"data"),("expected_profile_minus_1x_jk",exp,"expected_1x")):
        same(z[key],reps,"independent delete-block contrast: "+key)
        reported = summary[entry]["profile_minus_1x_transport_jk_se"]
        same([reported[f"{x:g}"] for x in f],jk_error(reps),"contrast SE: "+entry)
    joint_se = jk_error(joint_exp)
    result["expected_joint_transport_se"] = dict(
        definition="Audit-only pointwise SE of chi2(t,f)-chi2(tau0,1); not a confidence band",
        finite_points=int(np.isfinite(joint_se).sum()), shape=list(joint_se.shape),
        at_tau0={str(f[k]):float(joint_se[i,k]) for k in (4,5)})
    if pair is not None:
        tr,te,raw,_,_ = transfers(prod,end,estimator)
        dm,dv = fold(raw)
        m,v = fold(tr)
        h = fold(te)[0][i]
        ref = contrast(whole_surface(dm,dv,expected,err,g))
        sm = contrast(whole_surface(m,v,expected,err,g))
        c = pair["expected_profile_minus_1x"]
        for key, val in (("direct",ref),("log-slope",sm),("difference_slope_minus_direct",sm-ref),
                         ("paired_difference_jk_se",jk_error(np.array(exp)-paired_exp))):
            same(c[key],val,"expected paired contrast: "+key)
        result["expected_slope_minus_direct_jk_se"] = {
            str(f[k]):float(jk_error(np.array(exp)-paired_exp)[k]) for k in (4,5)}
        shapes = np.asarray(shapes)
        central = [shape_rms(dm[i],h,g),shape_rms(m[i],h,g)]
        for a,name in enumerate(("direct","log-slope")):
            record = pair[name+"_shape"]
            for key,value in zip(("rms_model","rms_holdout","rms_residual","rms_residual_jk_se"),
                                 (*central[a],jk_error(shapes[:,a,2]))):
                same(record[key],value,name+" "+key)
        same(pair["residual_rms_difference_slope_minus_direct"],central[1][2]-central[0][2],"shape difference")
        same(pair["residual_rms_difference_paired_jk_se"],jk_error(shapes[:,1,2]-shapes[:,0,2]),"paired shape SE")
        near = np.array(near)
        result["injection_contrast_jk_se"] = {}
        for p,fi in enumerate(idx):
            name = f"{f[fi]:g}"
            c = pair["heldout"][name]
            errors = jk_error(near[:,p])
            paired = jk_error(near[:,p,1]-near[:,p,0])
            result["injection_contrast_jk_se"][name] = dict(direct=float(errors[0]),
                    log_slope=float(errors[1]),slope_minus_direct=float(paired))
            for field in ("chi2_1x_minus_injected_f_jk_se","slope_minus_direct_contrast_jk_se"):
                if field not in c:
                    result["missing_published_fields"].append("heldout/"+name+"/"+field)
                elif field == "slope_minus_direct_contrast_jk_se":
                    same(c[field],paired,"heldout paired SE")
                else:
                    same([c[field][k] for k in ("direct","log-slope")],errors,"heldout contrast SE")
    return result


def direct(base, templates, directory, estimator="direct"):
    """Audit native output. Recompute Data numerics without reporting its best fit."""
    paths = [templates, *(directory / n for n in
             ("folded.npz", "scan.npz", "summary.json", "source_grid.csv", "support.csv"))]
    absent = [str(p) for p in paths if not p.is_file()]
    if absent:
        raise Incomplete("awaiting " + ", ".join(absent))
    with np.load(templates,allow_pickle=False) as meta:
        if str(meta["schema"]) == "hyperdir_material_v1":
            raise OutOfScope("material scan requires separate pooled-response/pin audit; material-template checks only the archive")
    baseline(base)
    with (base / "work/grid_status.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    with (directory / "source_grid.csv").open(newline="") as f:
        clone = list(csv.DictReader(f))
    require(len(clone) == len(rows), "missing frozen cells")
    for a, b in zip(rows, clone):
        require(all(a[k] == b[k] for k in ("cell_id", "key", "status", "in_scan")),
                "changed source mask")
        if a["status"] != "accepted":
            require(b["Nraw"] == b["Nraw_stat"] == "", "nonblank failed cell")
        else:
            require(np.allclose([float(a[k]) for k in ("Nraw", "Nraw_stat")],
                                [float(b[k]) for k in ("Nraw", "Nraw_stat")], rtol=1e-12, atol=0),
                    "changed source yield")
    active = [a for a in rows if a["status"] == "accepted"]
    ids = np.array([int(a["cell_id"]) for a in active])
    factors = np.arange(1,33)/4
    summary = read_json(directory / "summary.json")
    reco_only = summary.get("convention") == "reco_mc_no_bdt__data_over_wp_eff"
    require(reco_only or "convention" not in summary, "Unknown response convention")
    post = np.array([int(float(a["pre_mc" if reco_only else "post_mc"])) for a in active])
    eff = np.array([float(a["wp_eff"]) for a in active])
    require(summary["estimator"] == estimator, "unexpected estimator in summary")
    require(summary.get("truth_grid","coarse") == "coarse" and summary.get("inner_zero",False) is False,
            "coarse scan cannot apply a material inner pin")
    require(np.array_equal(summary["factors"],factors), "summary factor labels")
    require(summary["templates_sha256"] == digest(templates) and summary["grid_sha256"] == NOMINAL_LEDGER
            and summary["run_sha256"] == NOMINAL_MANIFEST and summary["tau_reference_ps"] == T0
            and summary["min_effective_endpoints"] == 20, "direct provenance/threshold mismatch")
    with np.load(templates, allow_pickle=False) as h:
        require(str(h["manifest_sha256"]) == TRANSPORT_MANIFEST and np.array_equal(h["factors"], factors),
                "template manifest/factor mismatch")
        files = json.loads(str(h["files"]))
        file_hash = hashlib.sha256("".join(x["sha256"] for x in files).encode()).hexdigest()
        require(file_hash == SOURCE_LIST,
                "weighted source digests/order mismatch")
        pt = np.array([1,2,3,4,5,6,8,10])
        cuts = 2.99131*np.array([.9,2.4,4,7.5,15,24])[None,:]/((pt[:-1]+pt[1:])/2)[:,None]
        require(str(h["schema"]) == "hyperdir_direct_v1" and np.array_equal(h["pt"],pt)
                and np.array_equal(h["radius"],[0,1.8,3,5,10,20,120]) and np.array_equal(h["ct_split"],cuts),
                "unexpected direct truth grid")
        chunks = h["chunks"]
        require(chunks.shape == (32,310,6) and (chunks[:,:,4] == np.arange(9100001,9100311)).all()
                and np.array_equal(chunks[:,:,:5], np.broadcast_to(chunks[0,:,:5], (32,310,5))),
                "missing or shifted chunk partition")
        n = np.arange(310)
        require((chunks[:,:,0] == n*20000).all() and (chunks[:,:,1] == (n+1)*20000).all()
                and (chunks[:,:,2] == n*1000).all() and (chunks[:,:,3] == 1000).all(),
                "unexpected primary cohort")
        require(sum(len(np.unique(v)) for v in chunks[:,:,5].T) == len(np.unique(chunks[:,:,5])),
                "transport seed crosses chunks")
        folds = json.loads(str(h["axes_json"]))["fold"]
        require(folds == ["training","injection","reference"], "unlabelled fold axis")
        prod, end = h["production"], h["surviving"]
        if prod.shape != (32,2,3,8,14) or end.shape != (32,2,3,8,168):
            raise Incomplete("missing or malformed factor, moment, fold or block")
        for x in (prod,end):
            require(np.isfinite(x).all() and (x >= 0).all(), "invalid endpoint moments")
            if np.any(x.sum(axis=-1) <= 0):
                raise Incomplete("empty factor/fold/block in transport template")
        require(np.allclose(prod, prod[3], rtol=1e-12, atol=0), "unpaired initial cohorts")
        # Independently streamed the 1x ROOT tree by event (not entry index).
        # Binds fold/block contents, not just the shape and names of the axes.
        require(np.array_equal(h["counts"][3], [6200000,6200000,3045466,5151])
                and moments_fingerprint(prod[3]) == "5849b89847355a32e37e93243759bef288717b89bceb30097839d27c6e9dc884"
                and moments_fingerprint(end[3]) == "36910c7f1d54bb743ac57b6854051fed2ad71222cca49c27ac66f64b7ce924d4",
                "1x truth fold/block moments differ from independent ROOT reduction")
        train, test, raw_train, slope, masks = transfers(prod,end,estimator)
        ratios = (train,test)
    reports = {"estimator":estimator, "templates_sha256":summary["templates_sha256"],
               "injections":{}, "physics_screen":"passed"}
    with np.load(directory / "folded.npz") as d, np.load(directory / "scan.npz") as z, np.load(
            base / "work/Scan/scan.npz") as nom:
        t, f = nom["tau_ps"], factors
        i, j = anchor(t, T0), anchor(f, 1.)
        for arc, axes in ((d,{"mu":["tau","f","cell"],"var":["tau","f","cell"],"supported":["f","cell"]}),
                          (z,{"chi2":["tau","f"],"expected_chi2":["tau","f"],"injection_chi2":["inj","tau","f"],
                              "expected_profile_minus_1x_jk":["deleted_block","f"]})):
            declared = json.loads(str(arc["axes_json"]))
            require(all(declared[k] == v for k,v in axes.items()),"wrong labeled axes")
            require(str(arc["estimator"]) == estimator, "estimator identity differs in archive")
            for k,v in (("cell_id",ids),("tau_ps",t),("factors",f),("group",nom["group"])):
                require(np.array_equal(arc[k], v), "changed scan axis/IDs: "+k)
            for k in ("raw","raw_err"):
                require(arc[k].shape == ids.shape and np.allclose(arc[k],nom[k],rtol=1e-12,atol=0),
                        "changed fit inputs: "+k)
            if reco_only:
                require(str(arc["convention"]) == summary["convention"], "Mixed response conventions")
                same(arc["wp_eff"], eff, "changed WP efficiency")
                same(arc["fit_yield"], nom["raw"]/eff, "wrong Data efficiency correction")
                same(arc["fit_yield_stat"], nom["raw_err"]/eff, "wrong fit statistics")
        require(float(d["tau_ref_ps"]) == T0, "folded reference lifetime")
        for key in ("radius_lo","radius_hi","ct_lo","ct_hi","pt_lo","pt_hi"):
            same(d[key],[float(row[key]) for row in active],"changed folded geometry: "+key)
        for k, correct in zip(("ratio_train","ratio_injection"), ratios):
            require(z[k].shape == correct.shape and np.allclose(z[k],correct,equal_nan=True,
                    rtol=1e-10,atol=1e-12), "independent endpoint ratio mismatch: "+k)
        occ, outside = z["truth_occupancy"], z["outside"]
        measured, fold = independent_response(base,active,t,cuts,reco_only)
        require(np.array_equal(measured,occ), "independent ordered response differs")
        require(occ.shape == (120,168) and np.all(occ >= 0) and outside.shape == (120,)
                and np.all(outside >= 0) and np.array_equal(occ.sum(axis=1)+outside,post),
                "changed selected MC support")
        missing = [(~np.isfinite(r)).astype(int) @ occ.T + outside for r in ratios]
        for k, expected in zip(("missing_rows","injection_missing_rows"),missing):
            require(np.array_equal(z[k],expected), "incorrect missing-row bookkeeping: "+k)
        require(np.array_equal(d["supported"],missing[0] == 0), "false support mask")
        with (directory / "support.csv").open(newline="") as fp:
            support = list(csv.DictReader(fp))
        require(len(support) == len(f)*len(ids), "incomplete support table")
        for row, (k,l) in zip(support,np.ndindex(len(f),len(ids))):
            require(float(row["factor"]) == f[k] and int(row["cell_id"]) == ids[l]
                    and int(row["reco_mc" if reco_only else "post_mc"]) == post[l] and int(row["train_missing"]) == missing[0][k,l]
                    and int(row["holdout_missing"]) == missing[1][k,l], "misaligned support table")
        if any(x.any() for x in missing):
            raise Incomplete("unsupported response cells; no limit or 1x conclusion")
        reports["support"] = dict(cells=len(ids), factors=len(f), lifetimes=len(t),
                                  outside=int(outside.sum()), missing_train=int(missing[0].sum()),
                                  missing_holdout=int(missing[1].sum()))
        mu, v, y, err, g = (d[k] for k in ("mu","var","fit_yield" if reco_only else "raw","fit_yield_stat" if reco_only else "raw_err","group"))
        require(mu.shape == v.shape == (len(t),32,120) and np.isfinite(mu).all() and (mu > 0).all()
                and np.isfinite(v).all() and (v > 0).all() and np.array_equal(mu[i,j],post)
                and np.array_equal(v[i,j],post), "non-unit folded 1x M or sumw2")
        for k, target in (("mu",ratios[0]), ("var",ratios[0]**2)):
            require(np.allclose(d[k][i], np.nan_to_num(target) @ occ.T, rtol=1e-10, atol=1e-8),
                    "factor-axis offset in folded "+k)
        ref_mu, ref_var = fold(train)
        same(mu,ref_mu,"whole folded mean differs")
        same(v,ref_var,"whole folded sumw2 differs")
        if estimator == "log-slope":
            same(z["raw_train_ratio"], raw_train, "unsmoothed transfer differs")
            same(z["log_slope"],slope,"signed GLS slope differs")
            same(z["supported_nonunit_factors"],masks[0].sum(axis=0)-masks[0][j],
                 "nonunit slope support differs")
        expected = z["expected"]
        require(np.array_equal(expected, d["asimov_1x"]) and np.isfinite(expected).all()
                and (expected > 0).all(), "invalid 1x Asimov")
        scale = expected / post
        require(all(np.allclose(scale[g == k],scale[g == k][0],rtol=1e-10) for k in np.unique(g)),
                "normalization varies within reco pT group")
        for group in np.unique(g):
            sel = g == group
            a, n, e2, m = scale[sel][0], y[sel], err[sel]**2, post[sel]
            terms = (a*m-n)*(m*e2+a*m*n)/(e2+a*a*m)**2
            require(abs(terms.sum()) <= 1e-8*max(1.,abs(terms).sum()),
                    "Asimov normalization not fitted at fixed (1,tau0)")
        injected = z["injected_y"]
        require(injected.shape == (32,120) and np.allclose(injected,
                scale*(np.nan_to_num(ratios[1]) @ occ.T), rtol=1e-10, atol=1e-8),
                "injected yields differ from independent fold ratio")
        inj = np.array(INJECT)
        require(np.array_equal(z["injection_f"],inj), "missing/misaligned injection")
        require(set(summary["heldout_injections"]) == {f"{x:g}" for x in inj}, "injection labels")
        zs = z["injection_chi2"]
        if zs.shape != (len(inj),len(t),len(f)):
            raise Incomplete("missing injection surfaces")
        if estimator == "log-slope":
            pair = read_json(directory/"method_comparison.json")
            require(pair["templates_sha256"] == summary["templates_sha256"]
                    and pair["grid_sha256"] == NOMINAL_LEDGER and pair["tau_reference_ps"] == T0
                    and pair["estimator_order"] == ["direct","log-slope"]
                    and np.array_equal(pair["factors"],f), "comparison provenance")
            direct_mu, direct_var = fold(raw_train)
        max_diff = 0.
        for kind, surf, sample in [("asimov", z["expected_chi2"], expected)] + [
                (str(x),zs[b],injected[np.flatnonzero(f==x)[0]]) for b,x in enumerate(inj)]:
            require(surf.shape == (len(t),32) and np.isfinite(surf).all() and (surf >= 0).all(),
                    "incomplete numerical surface: "+kind)
            published = (summary["expected_1x"] if kind == "asimov" else
                         summary["heldout_injections"][f"{float(kind):g}"])
            require(published["status"] == "complete" and np.allclose(
                published["profile"], surf.min(axis=0)-surf.min(), rtol=1e-9, atol=1e-8),
                "reported MC profile differs from surface: "+kind)
            rebuilt = whole_surface(ref_mu,ref_var,sample,err,g)
            same(surf,rebuilt,"absolute whole-surface mismatch: "+kind)
            max_diff = max(max_diff,float(np.max(abs(rebuilt-surf))))
            u,b = np.unravel_index(rebuilt.argmin(),rebuilt.shape)
            de = rebuilt-rebuilt.min()
            require((published["best_f"],published["best_tau_ps"]) == (f[b],t[u])
                    and published["grid_points_delta_le_1"] == f[de.min(axis=0)<=1].tolist(),
                    "published MC recovery or discrete support set differs: "+kind)
            same([published["profile_minus_1x"][f"{x:g}"] for x in f],contrast(rebuilt),
                 "signed profile contrast differs: "+kind)
            if kind == "asimov":
                require(surf[i,j] <= 1e-8 and (surf <= 1e-8).sum() == 1, "Asimov 1x failure")
                reports["expected_delta"] = {str(x): float(surf[:,f==x].min()-surf.min())
                                             for x in (1.25,1.5)}
            if kind in ("asimov","1.0"):
                # Describe discrete joint support without filling holes or interpolating.
                regions = {}
                for cutoff in (2.30,5.99):
                    region = de <= cutoff
                    regions[str(cutoff)] = dict(points=int(region.sum()),
                        factor_projection=f[region.any(axis=0)].tolist(),
                        tau_projection=t[region.any(axis=1)].tolist())
                reports.setdefault("joint_grid_support",{})[kind] = regions
            if kind != "asimov":
                idx = int(np.flatnonzero(f == float(kind))[0])
                same(published["delta_at_injected"],de[:,idx].min(),"injected profile ordinate")
                reports["injections"][kind] = dict(best_f=float(f[b]),best_tau=float(t[u]),
                        delta_truth_profile=float(de[:,idx].min()),delta_truth_joint=float(de[i,idx]))
                if estimator == "log-slope":
                    check_pair(pair["heldout"][f"{float(kind):g}"],f,t,i,idx,
                               whole_surface(direct_mu,direct_var,sample,err,g),rebuilt)
            if kind == "1.0":
                delta = surf-surf.min()
                reports["heldout_profile_at_1"] = float(delta[:,j].min())
                reports["heldout_joint_at_1_tau0"] = float(delta[i,j])
                reports["heldout_delta_le_1"] = f[delta.min(axis=0)<=1].tolist()
                if min(delta[0].min(),delta[-1].min(),delta[:,0].min(),delta[:,-1].min()) < 1e-8:
                    reports["physics_screen"] = "inconclusive: boundary minimum"
                elif min(delta[:,0].min(),delta[:,-1].min()) <= 1:
                    reports["physics_screen"] = "inconclusive: multiplier support reaches scan edge"
                if reports["heldout_profile_at_1"] > NormalDist().inv_cdf(.975)**2 or delta[i,j] > -2*math.log(.05):
                    reports["physics_screen"] = "failed: incompatible 1x injection"
        data_ref = raw_profile(np.column_stack((mu[i,j],v[i,j])),g,y,err)
        data_chi = z["chi2"]
        require(data_chi.shape == (len(t),len(f)) and np.isfinite(data_chi).all()
                and (data_chi >= 0).all() and np.isclose(data_chi[i,j],data_ref,rtol=1e-8,atol=1e-8)
                and (reco_only or np.isclose(nom["chi2"][i,anchor(nom["fraction"],1.)],data_ref,rtol=1e-8)),
                "absolute fixed-point chi2 differs from nominal")
        rebuilt = whole_surface(ref_mu,ref_var,y,err,g)
        same(data_chi,rebuilt,"observed whole surface differs (best blinded)")
        same(summary["data"]["profile"],rebuilt.min(axis=0)-rebuilt.min(),"observed profile mismatch")
        reports["max_absolute_chi2_error"] = max(max_diff,float(np.max(abs(rebuilt-data_chi))))
        jk = z["expected_profile_minus_1x_jk"]
        if jk.shape != (8,32) or not np.isfinite(jk).all() or (np.ptp(jk,axis=1) == 0).any():
            raise Incomplete("missing or uninformative jackknife profile")
        require(np.allclose(jk[:,j],0), "jackknife contrast not relative to 1x")
        se = np.sqrt(7/8*np.sum((jk-jk.mean(axis=0))**2,axis=0))
        saved = summary["expected_1x"]["profile_minus_1x_transport_jk_se"]
        require(np.allclose([saved[f"{x:g}"] for x in f],se,rtol=1e-9,atol=1e-8),
                "published jackknife uncertainty differs from saved blocks")
        reports["expected_contrast_jk_se"] = {str(x):float(se[np.flatnonzero(f==x)[0]]) for x in (1.25,1.5)}
        reports["uncertainty_audit"] = audit_errors(prod,end,estimator,masks,fold,z,g,y,err,expected,scale,i,f,
                                                     summary,pair if estimator == "log-slope" else None)
        if estimator == "log-slope":
            hold = fold(test[[j]])[0][:,0]
            for shift in (-20,20):
                ti = int(np.argmin(abs(t-(T0+shift))))
                pseudo = scale*hold[ti]
                check_pair(pair["lifetime_only"][f"{shift:+}ps"],f,t,ti,j,
                           whole_surface(direct_mu,direct_var,pseudo,err,g),
                           whole_surface(ref_mu,ref_var,pseudo,err,g))
            reports["lifetime_only"] = pair["lifetime_only"]
    return dict(level="native_endpoint_ratios_and_MC_numerical_screen", **reports)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="mode", required=True)
    for mode in ("baseline", "trees", "direct", "material-template"):
        cmd = sub.add_parser(mode)
        if mode == "material-template":
            cmd.add_argument("archive",type=Path)
            cmd.add_argument("--require-pin-evidence",action="store_true")
            continue
        if mode == "direct":
            cmd.add_argument("base", type=Path)
            cmd.add_argument("templates", type=Path)
            cmd.add_argument("--estimator", choices=("direct","log-slope"), default="direct")
            cmd.add_argument("--scope", choices=("software-preflight","artifacts-only"), default="artifacts-only")
        cmd.add_argument("directory", type=Path)
    a = p.parse_args()
    try:
        if a.mode == "direct":
            result = dict(scope=a.scope, **direct(a.base, a.templates, a.directory,a.estimator))
        elif a.mode == "material-template":
            result = material_template(a.archive,a.require_pin_evidence)
        else:
            result = (trees if a.mode == "trees" else baseline)(a.directory)
        code, result = 0, dict(status="passed", **result)
        if a.mode == "direct" and result["physics_screen"] != "passed":
            code = 2 if result["physics_screen"].startswith("inconclusive") else 1
            result.update(status="numerics_passed_physics_"+("inconclusive" if code == 2 else "failed"))
        if a.mode == "direct" and result["uncertainty_audit"]["missing_published_fields"]:
            if code == 0:
                code = 2
                result["status"] = "numerics_passed_publication_incomplete"
            result["publication_status"] = "incomplete: specified uncertainty fields not published"
    except OutOfScope as ex:
        code, result = 2, dict(status="outside_validation_scope", detail=str(ex))
    except (FileNotFoundError, Incomplete, EOFError, zipfile.BadZipFile, json.JSONDecodeError, KeyError) as ex:
        code, result = 2, dict(status="missing/incomplete", detail=str(ex))
    except (ValueError, OSError, TypeError, IndexError) as ex:
        code, result = 1, dict(status="failed", detail=str(ex))
    print(json.dumps(dict(check=a.mode, **result), allow_nan=False))
    return code


if __name__ == "__main__":
    sys.exit(main())
