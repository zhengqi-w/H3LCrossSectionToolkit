"""Build production-normalized, charge-resolved HyperDir endpoint histograms."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import uproot

from .geometry import sha
from .direct_axes import COARSE, GRIDS, MATERIAL, NQP, PT, truth_bin
from .likelihood import M
from .material_pool import TARGET, pool_map

FACTORS = np.arange(1, 33) / 4
R, CT_SPLIT, NBIN = COARSE.radius, COARSE.split, COARSE.size
BLOCKS = 8
FIELDS = ["event", "track", "pdg", "pt", "eta", "ptWeight", "endReason", "isDecay",
          "isTwoBody", "isAbsorbed", "startX", "startY", "startZ", "endX", "endY", "endZ"]
SCHEMA = COARSE.schema


def require(condition, message):
    if not condition:
        raise ValueError(message)


def chunks(meta):
    rows = meta["chunks"]
    arr = np.array([[c[k] for k in ("first_entry", "stop_entry", "event_offset", "events",
                                    "generation_seed", "transport_seed")] for c in rows], dtype=np.int64)
    a, b, e, n, gs, ts = arr.T
    require(len(arr) >= 4 * BLOCKS and a[0] == 0 and b[-1] == meta["entries"] and
            np.all((b > a) & (n > 0)) and np.array_equal(b[:-1], a[1:]) and
            np.all(e[1:] >= e[:-1] + n[:-1]) and
            all(len(np.unique(seed)) == len(arr) for seed in (gs, ts)), "Bad chunk index/seeds")
    return arr


def split(index):
    # 0 = training, 1 = independent injection, 2 = independent 1x reference.
    fold = np.where(index % 2 == 0, 0, np.where(index % 4 == 1, 1, 2))
    block = np.where(fold == 0, index // 2, index // 4) % BLOCKS
    return fold * BLOCKS + block


def fill(hist, slots, bins, weights):
    key = slots * hist.shape[-1] + bins
    for target, w in zip(hist, (weights, weights**2, None)):
        target += np.bincount(key, w, minlength=target.size).reshape(target.shape)


def accumulate(a, first, chunk, prod, end, grid=COARSE):
    p, eta, w = (a[k] for k in ("pt", "eta", "ptWeight"))
    q = (a["pdg"] < 0).astype(int)
    require(np.all((abs(a["pdg"]) == 1010010030) & np.isfinite(p) & np.isfinite(eta) &
                   np.isfinite(w) & (w > 0)), "Invalid primary kinematics/weight")
    idx = np.searchsorted(chunk[:, 1], np.arange(first, first+len(p)), side="right")
    ev0, nev = chunk[idx, 2], chunk[idx, 3]
    require(np.all((a["event"] >= ev0) & (a["event"] < ev0 + nev)), "Row/chunk event mismatch")
    slot = split(idx)
    rapidity = np.arcsinh(p * np.sinh(eta) / np.hypot(p, M))
    accept = (abs(rapidity) < 1) & (p >= PT[0]) & (p < PT[-1])
    qp = q * (len(PT)-1) + np.searchsorted(PT, p, side="right") - 1
    fill(prod, slot[accept], qp[accept], w[accept])

    decay = a["isDecay"] == 1
    two = a["isTwoBody"] == 1
    require(np.array_equal(decay, a["endReason"] == 1) and
            np.array_equal(a["isAbsorbed"] == 1, a["endReason"] == 2) and
            not np.any(two & ~decay), "Inconsistent HyperDir endpoint flags")
    s = accept & decay & two
    require(np.all((a["startX"][s] == 0) & (a["startY"][s] == 0)), "Nonzero transverse origin")
    dx, dy, dz = (a["end"+k][s] - a["start"+k][s] for k in "XYZ")
    r = np.hypot(dx, dy)
    ct = M * np.hypot(r, dz) / (p[s] * np.cosh(eta[s]))
    require(np.isfinite(ct+r).all(), "Nonfinite surviving endpoint")
    b = truth_bin(q[s], p[s], r, ct, grid)
    ok = b >= 0
    fill(end, slot[s][ok], b[ok], w[s][ok])
    return [len(p), int(accept.sum()), int(s.sum()), int((~ok).sum())]


def absorption_evidence(a):
    # Inspect actual interaction coordinates of ALL absorbed primaries, before
    # rapidity/pT/decay cuts. Never assign those primaries a weak-decay ct.
    mask = a["endReason"] == 2
    require(np.all((a["startX"] == 0) & (a["startY"] == 0)), "Material audit requires transverse origin")
    radius = np.hypot(a["absoX"][mask], a["absoY"][mask])
    require(np.isfinite(radius).all(), "Missing absorption coordinates")
    return len(radius), int((radius <= 1.5).sum()), radius.min(initial=np.inf)


def collect(path, f, entry, spectrum, grid=COARSE):
    require(sha(path) == entry["weighted_sha256"], f"Weighted ROOT SHA256 mismatch: {path}")
    material = grid is MATERIAL
    prod = np.zeros((2, 3*BLOCKS, NQP))
    end = np.zeros((3 if material else 2, 3*BLOCKS, grid.size))
    n_abs, n_inner, min_abs = 0, 0, np.inf
    counters = np.zeros(4, dtype=np.int64)
    digest = hashlib.sha256()
    with uproot.open(path, array_cache=None) as root:
        meta, wm, schema = (json.loads(str(root[k])) for k in (
            "production_chunk_index_json", "pt_weight_provenance_json", "truth_schema_json"))
        tree = root["hypertritoncandidates"]
        require(schema["schema"] == "hypertriton_transport_truth_v1" and
                wm["spectrum"] == spectrum and wm["weight_branch"] == "ptWeight" and
                all(wm[k] == entry[k] for k in ("factor", "source_sha256", "index_signature", "entries"))
                and wm["factor"] == meta["factor"] == f and meta["signature"] == wm["index_signature"]
                and tree.num_entries == meta["entries"] == wm["entries"], f"Provenance mismatch at {f}x")
        chunk = chunks(meta)
        for a in tree.iterate(FIELDS + (["absoX","absoY"] if material else []), step_size=250_000, library="np"):
            for k in ("event", "track", "pdg", "pt", "eta", "ptWeight"):
                digest.update(a[k].tobytes())
            counters += accumulate(a, int(counters[0]), chunk, prod, end, grid)
            if material:
                n, inner, minimum = absorption_evidence(a)
                n_abs, n_inner, min_abs = n_abs+n, n_inner+inner, min(min_abs,minimum)
        require(counters[0] == tree.num_entries, "Incomplete tree read")
    return (prod.reshape(2, 3, BLOCKS, NQP), end.reshape(-1, 3, BLOCKS, grid.size),
            chunk, digest.hexdigest(), counters, [n_abs,n_inner,min_abs])


def build(trees, output, grid="coarse"):
    grid = GRIDS[grid]
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        raise FileExistsError(output)
    manifest = trees / "pt_weight_manifest.json"
    m = json.loads(manifest.read_text())
    require(m["schema"] == "hypertriton_absorption_pt_reweighted_v1" and
            m["weight_branch"] == "ptWeight" and set(m["factors"]) == {f"{f:g}" for f in FACTORS},
            "Require the full weighted 0.25..8.00 grid (32 files)")
    prod, ends, audited, counts, indices = [], [], [], [], []
    seed_owner = {}
    abs_audit, endpoints = [], []
    for f in FACTORS:
        entry = m["factors"][f"{f:g}"]
        path = trees / f"absorption_tree_hypertriton_x{f:g}.root"
        p, e, chunk, cohort, n, audit = collect(path, f, entry, m["spectrum"], grid)
        if not prod:
            ref_chunks, ref_cohort = chunk, cohort
        require(np.array_equal(ref_chunks[:, :5], chunk[:, :5]) and ref_cohort == cohort,
                f"Unpaired initial cohort or changed generation seeds/chunks at {f}x")
        for i, seed in enumerate(chunk[:, 5]):
            require(seed_owner.setdefault(int(seed), i) == i, "Transport seed reused across chunks")
        indices.append(chunk)
        prod.append(p)
        ends.append(e[:2])
        if grid is MATERIAL:
            endpoints.append(e[2].sum(axis=1).astype(np.int64))
            abs_audit.append(audit)
        counts.append(n)
        audited.append(dict(path=str(path.resolve()), sha256=entry["weighted_sha256"]))
        print(f"{f:g}x: {n[1]} accepted primaries, {n[2]} two-body endpoints, {n[3]} outside R", flush=True)
    extra = {}
    if grid is MATERIAL:
        mapping = pool_map(np.asarray(ends)[:,:,0].sum(axis=2))
        extra = dict(atom_group=mapping, planning_target=TARGET, endpoint_entries=endpoints,
                     absorption_audit=abs_audit)
    with NamedTemporaryFile(dir=output.parent) as tmp:
        np.savez_compressed(tmp, schema=grid.schema, factors=FACTORS, pt=PT, radius=grid.radius, ct_split=grid.split,
                            production=prod, surviving=ends, counts=counts, chunks=indices,
                            cohort=ref_cohort, manifest_sha256=sha(manifest), files=json.dumps(audited), **extra,
                            axes_json=json.dumps({
                                "production": ["f", "moment", "fold", "block", "charge_pt"],
                                "surviving": ["f", "moment", "fold", "block", "truth_bin"],
                                "ct_split": ["truth_pt", "truth_R"],
                                "counts": ["f", "all/y_pt_accepted/two_body/outside_R"],
                                "chunks": ["f", "chunk", "first/stop/event_offset/events/gen_seed/transport_seed"],
                                "moment": ["sumw", "sumw2"], "fold": ["training", "injection", "reference"],
                                **({"atom_group":["truth_bin"], "endpoint_entries":["f","fold","truth_bin"],
                                    "absorption_audit":["f","all_absorbed/absorbed_le_1.5cm/min_abs_radius_cm"]}
                                   if grid is MATERIAL else {})}))
        tmp.flush()
        os.link(tmp.name, output)  # publish complete archive without replacing existing work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--grid", choices=GRIDS, default="coarse")
    args = parser.parse_args()
    build(args.trees, args.output, args.grid)


if __name__ == "__main__":
    main()
