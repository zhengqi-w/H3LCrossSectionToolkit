"""Fold the discrete HyperDir endpoint ratios into the frozen LHC25 raw yields."""

import argparse
import hashlib
import json
from pathlib import Path
from shutil import copyfile

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .convention import CONVENTION, fit_inputs
from .direct_axes import GRIDS, MATERIAL
from .direct_method_checks import numbers, reco_shape, recovery
from .direct_response import frozen_grid, replay
from .direct_slope import fit_log_slope
from .direct_templates import BLOCKS, CT_SPLIT, FACTORS, NBIN, NQP, PT, R, SCHEMA, require
from .geometry import sha
from .likelihood import C, axis, profile
from .material_pool import TARGET, group_starts, mapping_rows, pool_map

MIN_NEFF = 20
ONE = list(FACTORS).index(1.)
INJECT = (.25, .5, .75, 1., 1.25, 1.5, 4., 8.)
ESTIMATORS = ("direct", "log-slope")
QP_OF_BIN = np.arange(NBIN) // ((len(R)-1)*2)


def divide(num, den):
    out = np.full(np.broadcast_shapes(num.shape, den.shape), np.nan)
    return np.divide(num, den, out=out, where=den > 0)


def read_templates(path, with_layout=False):
    with np.load(path, allow_pickle=False) as z:
        grid = next((g for g in GRIDS.values() if g.schema == str(z["schema"])), None)
        require(grid is not None and all(np.array_equal(z[k], v) for k, v in (
            ("factors", FACTORS), ("pt", PT), ("radius", grid.radius), ("ct_split", grid.split))),
            "Incompatible direct endpoint archive/axes")
        p, e = z["production"], z["surviving"]
        for a, n in ((p, NQP), (e, grid.size)):
            require(a.shape == (len(FACTORS), 2, 3, BLOCKS, n) and
                    np.all(np.isfinite(a) & (a >= 0)), "Invalid count moments")
        require(np.allclose(p, p[ONE], rtol=1e-12, atol=0), "Changed primary cohort")
        mapping = np.arange(grid.size)
        layout = dict(grid=grid, table=None, audit=None, pin_allowed=False)
        if grid is MATERIAL:
            train = e[:,:,0].sum(axis=2)
            mapping = pool_map(train)
            require(float(z["planning_target"]) == TARGET and np.array_equal(mapping,z["atom_group"]),
                    "Training-only pool map mismatch")
            audit, counts = z["absorption_audit"], z["endpoint_entries"]
            require(audit.shape == (len(FACTORS),3) and np.isfinite(audit[:,:2]).all() and
                    np.all((audit[:,0]>=audit[:,1]) & (audit[:,1]>=0)) and
                    np.all(audit[:,:2] == np.floor(audit[:,:2])) and
                    np.array_equal(audit[:,1]>0, audit[:,2]<=1.5) and
                    np.all(np.where(audit[:,0]>0,np.isfinite(audit[:,2]),np.isposinf(audit[:,2]))) and
                    np.all(audit[:,2]>=0), "Invalid all-factor absorption evidence")
            require(counts.shape == (len(FACTORS),3,grid.size) and np.issubdtype(counts.dtype,np.integer)
                    and np.all(counts>=0) and np.array_equal(counts.sum(axis=(1,2)),z["counts"][:,2]-z["counts"][:,3]),
                    "Invalid material endpoint counts")
            layout.update(table=list(mapping_rows(mapping,train,counts[:,0])), audit=audit,
                          pin_allowed=bool((audit[:,0]>0).all() and not audit[:,1].any()),
                          manifest_sha256=str(z["manifest_sha256"]), cohort=str(z["cohort"]),
                          chunks_sha256=hashlib.sha256(z["chunks"].tobytes()).hexdigest())
            e = np.add.reduceat(e,group_starts(mapping),axis=-1)
        starts = group_starts(mapping)
        nr = len(grid.radius)-1
        layout.update(mapping=mapping, qp=starts//(2*nr), inner=grid.radius[(starts//2)%nr+1]<=1.5)
        return (p,e,layout) if with_layout else (p,e)


def ratio(p, e, source=0, reference=0, omit=None, threshold=MIN_NEFF, qp=QP_OF_BIN):
    # Each input: factor, moment (sumw/sumw2), production fold, block, bin.
    def density(fold):
        keep = np.arange(BLOCKS) != (-1 if omit is None else omit)
        ep = e[:, :, fold][:, :, keep].sum(axis=2)
        pr = p[:, :, fold][:, :, keep].sum(axis=2)[..., qp]
        d = divide(ep[:, 0], pr[:, 0])
        ok = ((divide(ep[:, 0]**2, ep[:, 1]) >= threshold) &
              (divide(pr[:, 0]**2, pr[:, 1]) >= threshold))
        return d, ok
    num, ok = density(source)
    den, base_ok = (num, ok) if source == reference else density(reference)
    weights = divide(num, den[ONE])
    return np.where(ok & base_ok[ONE], weights, np.nan)


class Response:
    """Exact generated-ct lifetime sum, sparse in (reco cell, truth bin)."""

    def __init__(self, rows, tau, tau0, nbin=NBIN):
        self.nt, self.nc = len(tau), len(rows)
        self.count = np.zeros((self.nc, nbin), int)
        self.outside = np.zeros(self.nc, int)
        index, bins, first, second = [], [], [], []
        slopes = (1/tau0 - 1/tau) / C
        for i, (b, ct) in enumerate(rows):
            self.outside[i] = np.count_nonzero(b < 0)
            ok = b >= 0
            used, ids = np.unique(b[ok], return_inverse=True)
            self.count[i] = np.bincount(b[ok], minlength=nbin)
            if not len(used):
                continue
            decay = ct[ok]
            for t, slope in enumerate(slopes):
                w = np.exp(slope * decay)
                first.append(np.bincount(ids, w))
                second.append(np.bincount(ids, w*w))
                index.append(np.full(len(used), t*self.nc+i))
                bins.append(used)
        shape = (self.nt*self.nc, nbin)
        if first:
            keys = np.concatenate(index), np.concatenate(bins)
            self.mat, self.sq = (csr_matrix((np.concatenate(a), keys), shape=shape)
                                 for a in (first, second))
        else:
            self.mat, self.sq = csr_matrix(shape), csr_matrix(shape)

    def fold(self, ratios, ref_t=None):
        bad = self.count @ (~np.isfinite(ratios)).T + self.outside[:, None]
        weights = np.nan_to_num(ratios, nan=0.)  # invalid cells are marked below, not fitted
        sl = slice(None) if ref_t is None else slice(ref_t*self.nc, (ref_t+1)*self.nc)
        mu, var = ((m[sl] @ w.T).reshape(-1, self.nc, len(w)).transpose(0, 2, 1)
                   for m, w in ((self.mat, weights), (self.sq, weights**2)))
        mu[:, bad.T > 0] = np.nan
        var[:, bad.T > 0] = np.nan
        return mu, var, bad.T


def surface(mu, var, raw, err, groups):
    good = np.all(np.isfinite(mu) & (mu > 0) & np.isfinite(var) & (var > 0), axis=(0, 2))
    z = np.full(mu.shape[:2], np.nan)
    pred = np.full_like(mu, np.nan)
    if good.any() and np.isfinite(raw).all():
        z[:, good], pred[:, good] = profile(mu[:, good], var[:, good], raw, err, groups)
    return z, pred


def summary(z, tau):
    ok = np.isfinite(z).all(axis=0)
    if not ok.any():
        return {"status": "unsupported", "profile": [None]*len(FACTORS)}
    k, j = np.unravel_index(np.nanargmin(z), z.shape)
    values = z[:, ok].min(axis=0)
    curve = np.full(len(ok), np.nan)
    curve[ok] = values
    delta = curve - z[k, j]
    return dict(status="complete" if ok.all() else "incomplete_grid", best_f=float(FACTORS[j]),
                best_tau_ps=float(tau[k]), chi2_min=float(z[k, j]),
                best_on_axis_edge=bool(k in (0, len(tau)-1) or j in (0, len(ok)-1)),
                profile=[float(x) if np.isfinite(x) else None for x in delta],
                grid_points_delta_le_1=FACTORS[delta <= 1].tolist(),
                profile_minus_1x={f"{f:g}": float(curve[i]-curve[ONE])
                                  if ok[i] and ok[ONE] else None for i, f in enumerate(FACTORS)})


def jackknife(samples):
    a = np.array(samples)
    return np.sqrt((len(a)-1)/len(a) * np.sum((a-a.mean(axis=0))**2, axis=0))


def archive(path, data, axes):
    require(data.keys() == axes.keys() and all(np.ndim(v) == len(axes[k]) for k, v in data.items()),
            f"Axis declaration mismatch: {path}")
    np.savez_compressed(path, **data, axes_json=json.dumps(axes))


def save_folded(out, active, tau0, arrays, estimator):
    folded = {k: arrays[k] for k in ("factors", "tau_ps", "group", "raw", "raw_err", "fit_yield", "fit_yield_stat", "wp_eff")}
    for k in ("cell_id", "pt_lo", "pt_hi", "radius_lo", "radius_hi", "ct_lo", "ct_hi"):
        folded[k] = active[k].to_numpy()
    folded.update(mu=arrays.pop("mu"), var=arrays.pop("mc_sumw2"), asimov_1x=arrays["expected"],
                  tau_ref_ps=tau0, supported=arrays["missing_rows"] == 0, estimator=estimator, convention=CONVENTION)
    axes = {k: ["cell"] for k in folded}
    axes.update(mu=["tau", "f", "cell"], var=["tau", "f", "cell"], tau_ps=["tau"],
                factors=["f"], tau_ref_ps=[], supported=["f", "cell"], estimator=[], convention=[])
    archive(out/"folded.npz", folded, axes)


def contrast(z):
    best = np.min(z, axis=0)
    return best - best[ONE]


def evaluate(p, e, resp, tau, t0, y, err, groups, estimator="direct", qp=QP_OF_BIN, zero_mask=None):
    require(estimator in ESTIMATORS, f"Unknown estimator: {estimator}")
    it = list(tau).index(t0)
    raw_train, test = ratio(p, e, qp=qp), ratio(p, e, 1, 2, qp=qp)
    smooth = estimator == "log-slope"
    support = np.isfinite(raw_train)

    def calibrate(raw, omit=None):
        keep = np.arange(BLOCKS) != (-1 if omit is None else omit)
        moments = e[:, :, 0][:, :, keep].sum(axis=2)
        w, beta = fit_log_slope(raw, moments, support)
        if zero_mask is not None:
            beta[zero_mask & np.isfinite(beta)] = 0.
            w[zero_mask[None,:] & np.isfinite(w)] = 1.
        return w, beta

    train, slope = calibrate(raw_train) if smooth else (raw_train, None)
    mu, var, missing = resp.fold(train)
    held, _, held_missing = resp.fold(test, ref_t=it)
    held = held[0]
    z, pred = surface(mu, var, y, err, groups)
    obs = summary(z, tau)
    scale = pred[it, ONE] / mu[it, ONE]
    expected = scale * mu[it, ONE]
    ze, _ = surface(mu, var, expected, err, groups)
    ex = summary(ze, tau)
    injected, zi = {}, []
    if smooth:
        baseline, base_var, _ = resp.fold(raw_train)
        ref_grid, _ = surface(baseline, base_var, expected, err, groups)
        comparison = dict(factors=FACTORS.tolist(), heldout={}, lifetime_only={},
                          estimator_order=["direct", "log-slope"])

    def paired_recovery(pseudo, t, f, slope_grid=None):
        a = surface(baseline, base_var, pseudo, err, groups)[0]
        b = surface(mu, var, pseudo, err, groups)[0] if slope_grid is None else slope_grid
        return {"direct": recovery(a, tau, t, f), "log-slope": recovery(b, tau, t, f)}

    for f in INJECT:
        j = list(FACTORS).index(f)
        grid, _ = surface(mu, var, scale * held[j], err, groups)
        inj = summary(grid, tau)
        inj["delta_at_injected"] = inj["profile"][j]
        injected[f"{f:g}"] = inj
        zi.append(grid)
        if smooth:
            comparison["heldout"][f"{f:g}"] = paired_recovery(scale*held[j], it, f, grid)
    if smooth:
        # Lifetime-only stress: unsmoothed, independent 1x transport endpoints;
        # tilt individual generated ct values, never the reconstructed ct centers.
        for shift in (-20., 20.):
            candidates = np.flatnonzero((tau-t0)*shift > 0)
            if len(candidates):
                t = candidates[np.argmin(abs(tau[candidates]-(t0+shift)))]
                h = resp.fold(test[[ONE]], ref_t=t)[0][0, 0]
                comparison["lifetime_only"][f"{shift:+g}ps"] = paired_recovery(scale*h, t, 1.)
            else:
                comparison["lifetime_only"][f"{shift:+g}ps"] = {"status": "outside_tau_axis"}

    # Delete corresponding production blocks across ALL factors together. The
    # leave-one-block estimator is conditional on the nominal support decision.
    d_obs, d_exp, d_train, d_test, d_held = [], [], [], [], []
    direct_exp_jk, shape_jk, slope_jk = [], [], []
    near_jk = {f: [] for f in (.25, .5, .75, 1.25, 1.5)}
    for block in range(BLOCKS):
        raw = ratio(p, e, omit=block, threshold=1, qp=qp)
        raw[~support] = np.nan
        tr, beta = calibrate(raw, block) if smooth else (raw, None)
        te = ratio(p, e, 1, 2, omit=block, threshold=1, qp=qp)
        tr[~np.isfinite(train)] = np.nan
        te[~np.isfinite(test)] = np.nan
        m, v, _ = resp.fold(tr)
        d_obs.append(contrast(surface(m, v, y, err, groups)[0]))
        d_exp.append(contrast(surface(m, v, expected, err, groups)[0]))
        h = resp.fold(te, ref_t=it)[0][0]
        if smooth:
            dm, dv, _ = resp.fold(raw)
            direct_exp_jk.append(contrast(surface(dm, dv, expected, err, groups)[0]))
            shape_jk.append([reco_shape(dm[it], h, groups), reco_shape(m[it], h, groups)])
            slope_jk.append(beta)
            for f, samples in near_jk.items():
                j = list(FACTORS).index(f)
                pair = [ONE, j]
                contrasts = []
                for means, variances in ((dm, dv), (m, v)):
                    grid, _ = surface(means[:, pair], variances[:, pair], scale*h[j], err, groups)
                    one, injected_f = grid.min(axis=0)
                    contrasts.append(one - injected_f)
                samples.append(contrasts)
        d_held.append(h)
        d_train.append(tr)
        d_test.append(te)
    best_pred = np.full_like(y, np.nan)
    best_err = best_pred.copy()
    if np.isfinite(z).any():
        i, j = np.unravel_index(np.nanargmin(z), z.shape)
        best_pred = pred[i, j]
        best_err = best_pred / mu[i, j] * np.sqrt(var[i, j])
    dout, dexp = jackknife(d_obs), jackknife(d_exp)
    for report, errors in ((obs, dout), (ex, dexp)):
        report["profile_minus_1x_transport_jk_se"] = {
            f"{f:g}": float(v) if np.isfinite(v) else None for f, v in zip(FACTORS, errors)}
    result = dict(data=obs, expected_1x=ex, heldout_injections=injected)
    arrays = dict(factors=FACTORS, tau_ps=tau, chi2=z, expected_chi2=ze, injection_f=INJECT,
                  injection_chi2=zi, mu=mu, mc_sumw2=var, fit_yield=y, fit_yield_stat=err, group=groups,
                  expected=expected, injected_y=scale*held, injected_y_jk_se=scale*jackknife(d_held),
                  ratio_train=train, ratio_train_jk_se=jackknife(d_train), ratio_injection=test,
                  ratio_injection_jk_se=jackknife(d_test), missing_rows=missing,
                  injection_missing_rows=held_missing, outside=resp.outside, truth_occupancy=resp.count,
                  profile_minus_1x_jk=d_obs, expected_profile_minus_1x_jk=d_exp,
                  best_prediction=best_pred, best_prediction_mc_stat=best_err)
    if smooth:
        de, se = contrast(ref_grid), contrast(ze)
        comparison["expected_profile_minus_1x"] = {
            "direct": numbers(de), "log-slope": numbers(se), "difference_slope_minus_direct": numbers(se-de),
            "paired_difference_jk_se": numbers(jackknife(np.array(d_exp)-direct_exp_jk))}
        for f, samples in near_jk.items():
            se = jackknife(samples)
            comparison["heldout"][f"{f:g}"]["chi2_1x_minus_injected_f_jk_se"] = dict(
                zip(ESTIMATORS, numbers(se)))
            a, b = np.array(samples).T
            comparison["heldout"][f"{f:g}"]["slope_minus_direct_contrast_jk_se"] = numbers(
                [jackknife(b-a)])[0]
        shape = np.array([reco_shape(baseline[it], held, groups), reco_shape(mu[it], held, groups)])
        err_shape = jackknife(shape_jk)
        for i, name in enumerate(ESTIMATORS):
            comparison[name+"_shape"] = {key: numbers(v) for key, v in zip(
                ("rms_model", "rms_holdout", "rms_residual", "rms_residual_jk_se"),
                (*shape[i], err_shape[i,2]))}
        comparison["residual_rms_difference_slope_minus_direct"] = numbers(shape[1,2]-shape[0,2])
        comparison["residual_rms_difference_paired_jk_se"] = numbers(jackknife(
            np.array(shape_jk)[:,1,2] - np.array(shape_jk)[:,0,2]))
        result["method_comparison"] = comparison
        arrays.update(log_slope=slope, log_slope_jk_se=jackknife(slope_jk),
                      raw_train_ratio=raw_train, supported_nonunit_factors=support.sum(axis=0)-support[ONE])
    return result, arrays


def scan(templates, base, output, estimator="direct", inner_zero=False):
    base, output = base.resolve(), output.resolve()
    require(output != base and base not in output.parents, "Output must be outside the frozen run")
    lay, cfg, grid, active = frozen_grid(base)
    grid_hash, run_hash = sha(lay.work/"grid_status.csv"), sha(lay.pre/"run.json")
    p, e, layout = read_templates(templates, with_layout=True)
    truth = layout["grid"]
    require(not inner_zero or (estimator=="log-slope" and truth is MATERIAL and layout["pin_allowed"]),
            "--inner-zero requires material log-slope and verified zero inner absorptions in every input")
    output.mkdir(parents=True, exist_ok=False)
    copyfile(lay.work/"grid_status.csv", output/"source_grid.csv")
    if truth is MATERIAL:
        pd.DataFrame(layout["table"]).to_csv(output/"truth_mapping.csv",index=False)
        audit = pd.DataFrame(layout["audit"],columns=["all_absorbed","absorbed_le_1p5_cm","min_abs_radius_cm"])
        audit.insert(0,"factor",FACTORS)
        audit.to_csv(output/"inner_audit.csv",index=False)
    rows = []
    for i, cell in enumerate(active.to_dict("records"), 1):
        b,ct = replay(lay, cfg, cell, truth)
        mapped = b.copy()
        mapped[b>=0] = layout["mapping"][b[b>=0]]
        rows.append((mapped,ct))
        if i % 20 == 0:
            print(f"Pre-BDT reco cells: {i}/{len(active)} accepted cells", flush=True)
    s = cfg["scan"]
    tau0 = s["reference_tau_ps"]
    tau = axis(s["lifetime_ps"], tau0)
    groups = np.unique(active[["pt_lo", "pt_hi"]].to_numpy(), axis=0, return_inverse=True)[1].ravel()
    resp = Response(rows, tau, tau0, len(layout["qp"]))
    raw, stat, eff = (active[k].to_numpy() for k in ("Nraw", "Nraw_stat", "wp_eff"))
    y, err = fit_inputs(raw, stat, eff)
    result, arrays = evaluate(p, e, resp, tau, tau0, y, err,
                              groups, estimator, layout["qp"], layout["inner"] if inner_zero else None)
    arrays.update(raw=raw, raw_err=stat, wp_eff=eff, convention=CONVENTION)
    ids = active.cell_id.to_numpy()
    save_folded(output, active, tau0, arrays, estimator)
    arrays["cell_id"] = ids
    axes = {
        "factors": ["f"], "tau_ps": ["tau"], "chi2": ["tau","f"], "expected_chi2": ["tau","f"],
        "injection_f": ["inj"], "injection_chi2": ["inj","tau","f"],
        **{k: ["cell"] for k in ("cell_id", "raw", "raw_err", "fit_yield", "fit_yield_stat", "wp_eff", "group", "expected", "outside",
                                 "best_prediction", "best_prediction_mc_stat")},
        **{k: ["f","cell"] for k in ("injected_y", "injected_y_jk_se", "missing_rows", "injection_missing_rows")},
        **{k: ["f","truth_bin"] for k in ("ratio_train", "ratio_injection", "ratio_train_jk_se",
                                          "ratio_injection_jk_se")},
        "truth_occupancy": ["cell","truth_bin"], "profile_minus_1x_jk": ["deleted_block","f"],
        "expected_profile_minus_1x_jk": ["deleted_block","f"]}
    arrays["estimator"] = estimator
    axes["estimator"] = []
    axes["convention"] = []
    if "method_comparison" in result:
        comparison = result.pop("method_comparison")
        comparison.update(templates_sha256=sha(templates), grid_sha256=grid_hash, tau_reference_ps=tau0)
        (output/"method_comparison.json").write_text(json.dumps(comparison, indent=2, allow_nan=False)+"\n")
        result["method_comparison_file"] = "method_comparison.json"
        axes.update(log_slope=["truth_bin"], log_slope_jk_se=["truth_bin"],
                    raw_train_ratio=["f","truth_bin"], supported_nonunit_factors=["truth_bin"])
    archive(output/"scan.npz", arrays, axes)
    status = pd.DataFrame(dict(factor=np.repeat(FACTORS, len(ids)), cell_id=np.tile(ids, len(FACTORS)),
                               reco_mc=np.tile(active.pre_mc.astype(int), len(FACTORS)),
                               train_missing=arrays["missing_rows"].ravel(),
                               holdout_missing=arrays["injection_missing_rows"].ravel()))
    status.to_csv(output/"support.csv", index=False)
    if truth is MATERIAL:
        result.update({k:layout[k] for k in ("manifest_sha256","cohort","chunks_sha256","pin_allowed")})
        result.update(planning_target=TARGET, raw_truth_atoms=truth.size, effective_truth_groups=len(layout["qp"]))
        if estimator == "log-slope":
            table = pd.DataFrame(layout["table"]).drop_duplicates("group").sort_values("group")
            table = table[["group","charge","pt_lo","pt_hi","group_r_lo","group_r_hi","pooling",
                           "ct_half","ct_split_cm","min_train_group_entries","min_train_group_neff"]].copy()
            table.loc[table.pooling != "half_ct",["ct_half","ct_split_cm"]] = np.nan
            table["H"] = -arrays["log_slope"]
            table["H_jk_se"] = arrays["log_slope_jk_se"]
            table["inner_constraint_applied"] = inner_zero & layout["inner"] & np.isfinite(table["H"])
            table.to_csv(output/"material_H.csv",index=False,na_rep="")
    result.update(truth_grid=truth.name, inner_zero=inner_zero, estimator=estimator,
                  factors=FACTORS.tolist(), templates_sha256=sha(templates), grid_sha256=grid_hash,
                  run_sha256=run_hash, base=str(base), source_counts=grid.status.value_counts().to_dict(),
                  norm_groups=active[["pt_lo", "pt_hi"]].drop_duplicates().sort_values("pt_lo").values.tolist(),
                  tau_reference_ps=tau0, min_effective_endpoints=MIN_NEFF,
                  convention=CONVENTION, statistic="mass-fit stat / fixed wp_eff + scaled reco MC sumw2; transport jackknife separate",
                  holdout="even chunks train; 1 mod 4 injection / 3 mod 4 independent 1x reference")
    (output/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print("Data:", result["data"]["status"], "| expected profile relative to 1x:",
          {str(f): result["expected_1x"].get("profile_minus_1x", {}).get(f"{f:g}") for f in (1.25, 1.5)})
    if any(r["status"] != "complete" for r in (result["data"], result["expected_1x"],
                                                *result["heldout_injections"].values())):
        raise SystemExit("Incomplete support; diagnostics retained. Do not interpret a partial grid as a limit.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("templates", "base", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--estimator", choices=ESTIMATORS, default="direct",
                        help="training transfer only; independent injections always use raw endpoint ratios")
    parser.add_argument("--inner-zero", action="store_true", help="evidence-gated material log-slope control")
    a = parser.parse_args()
    scan(a.templates, a.base, a.output, a.estimator, a.inner_zero)


if __name__ == "__main__":
    main()
