"""Truth reweighting, detector folding and reco-pT-normalized likelihood."""

import json

import numpy as np
import uproot

from .convention import CONVENTION, fit_inputs
from .geometry import sha

C = 0.0299792458  # cm/ps
M = 2.99131


def axis(spec, anchor):
    lo, hi, step = spec
    if not 0 < lo <= anchor <= hi or step <= 0 or hi <= lo:
        raise ValueError(f"Invalid scan range {spec} with reference {anchor}")
    return np.unique(np.r_[np.arange(lo, hi, step), hi, anchor])


def exposure(maps, q, pt, eta, radius):
    idx = []
    for values, key in [(pt, "pt"), (abs(eta), "eta"), (radius, "r")]:
        j = np.searchsorted(maps[key], values, side="right") - 1
        if not np.all((j >= 0) & (j < len(maps[key]) - 1)):
            raise ValueError(f"Truth outside HyperDir {key} support; no extrapolation")
        idx.append(j)
    p, e, r = idx
    if not maps["train_exposed"][q, p, e, r].all():
        raise ValueError("Unsupported charge/pt/eta/r transport cell")
    a = maps["train"][q, p, e, r]
    b = maps["train"][q, p, e, r + 1]
    h = a + (b - a) * (radius - maps["r"][r]) / np.diff(maps["r"])[r]
    if not np.all(np.isfinite(h) & (h >= 0)) or np.any(h[radius < 1.5] != 0):
        raise ValueError("Invalid HyperDir optical depth")
    return h


def mix_weights(cfg):
    s = cfg["scan"]
    events, den = [], []
    for name in cfg["run"]["periods"]:
        ds = cfg["datasets"][name]
        with uproot.open(ds["analysisresults_path"]) as ar:
            h, ed = ar[s["event_hist"]].to_numpy()
            lo, hi = s["centrality"]
            if not (lo in ed and hi in ed):
                raise ValueError("Centrality interval splits event histogram bins")
            events.append(float(h[(ed[:-1] >= lo) & (ed[1:] <= hi)].sum()))
        n = 0
        with uproot.open(ds["mc_path"]) as mc:
            trees = [
                k
                for k in mc.keys(recursive=True, cycle=False)
                if k.split("/")[-1] == "O2mchypcands"
            ]
            if not trees:
                raise ValueError(f"No MC trees in {ds['mc_path']}")
            for key in trees:
                for a in mc[key].iterate(
                    ["fGenPt", "fGenEta", "fIsTwoBodyDecay"],
                    library="np",
                    step_size="32 MB",
                ):
                    pt = abs(a["fGenPt"])
                    y = np.arcsinh(pt * np.sinh(a["fGenEta"]) / np.hypot(pt, M))
                    lo, hi = s["gen_pt"]
                    n += np.count_nonzero(
                        a["fIsTwoBodyDecay"].astype(bool)
                        & (pt >= lo)
                        & (pt < hi)
                        & (abs(y) < s["gen_abs_y_max"])
                    )
        den.append(int(n))
    if min(events) <= 0 or min(den) <= 0:
        raise ValueError("Empty event or generator normalization")
    return np.array(events) / sum(events) / den, dict(
        events=events, generated=den, periods=cfg["run"]["periods"]
    )


def profile(mu, var, raw, err, groups):
    # Profile independent Gaussian MC template nuisances and one amplitude per group.
    chi = np.zeros(mu.shape[:-1])
    pred = np.empty_like(mu)
    for group in np.unique(groups):
        k = groups == group
        m, v = mu[..., k], var[..., k]
        y, e = raw[k], err[k] ** 2
        a = y.sum() / m.sum(axis=-1)
        for _ in range(100):
            scale = a[..., None]
            d = y - scale * m
            vv = e + scale**2 * v
            step = (m * d / vv + scale * v * (d / vv) ** 2).sum(axis=-1) / (
                m * m / vv
            ).sum(axis=-1)
            a = a + step
            if not np.all(np.isfinite(a) & (a > 0)):
                raise ValueError("Unphysical group normalization")
            if np.max(abs(step / a)) < 1e-10:
                break
        else:
            raise ValueError("Unconverged normalization")
        scale = a[..., None]
        pred[..., k] = scale * m
        chi += ((y - scale * m) ** 2 / (e + scale**2 * v)).sum(axis=-1)
    return chi, pred


def fold(rows, f, tau, t0):
    # Each entry belongs to one reconstructed cell. This evaluates the exact
    # two-dimensional grid without discretizing truth decay length.
    mu = np.zeros((len(tau), len(f), len(rows)))
    var = np.zeros_like(mu)
    for i, (ct, h, w) in enumerate(rows):
        for start in range(0, len(ct), 8192):
            sel = slice(start, start + 8192)
            a = np.exp(-np.outer((1 / tau - 1 / t0) / C, ct[sel]))
            b = np.exp(-np.outer(h[sel], f - 1)) * w[sel, None]
            mu[:, :, i] += a @ b
            var[:, :, i] += (a * a) @ (b * b)
    if not np.all(np.isfinite(mu) & (mu > 0) & np.isfinite(var) & (var > 0)):
        raise ValueError("Empty or invalid folded template")
    return mu, var


def write_scan(cfg, out, cells, rows, mix, info):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s = cfg["scan"]
    t0 = s["reference_tau_ps"]
    f, tau = axis(s["fraction"], 1), axis(s["lifetime_ps"], t0)
    mu, var = fold(rows, f, tau, t0)
    raw, stat, eff, gr = (cells[k].to_numpy() for k in ("raw", "raw_err", "wp_eff", "group"))
    y, e = fit_inputs(raw, stat, eff)
    z, p = profile(mu, var, y, e, gr)
    ref = (np.flatnonzero(tau == t0)[0], np.flatnonzero(f == 1)[0])
    asimov, _ = profile(mu, var, p[ref], e, gr)
    if asimov[ref] > 1e-8 or asimov[ref] - asimov.min() > 1e-8:
        raise ValueError("Reference Asimov failed")
    i, j = np.unravel_index(z.argmin(), z.shape)
    delta = z - z.min()
    np.savez_compressed(
        out / "scan.npz",
        tau_ps=tau,
        fraction=f,
        chi2=z,
        delta_chi2=delta,
        asimov=asimov,
        expectation=p[i, j],
        raw=raw, raw_err=stat, wp_eff=eff,
        fit_yield=y, fit_yield_stat=e, convention=CONVENTION,
        group=gr,
        cell_id=cells.get("cell_id", cells.index).to_numpy(),
    )
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.4), layout="constrained")
    im = ax[0].pcolormesh(
        f, tau, delta, shading="nearest", cmap="viridis", rasterized=True
    )
    levels = [v for v in [2.30, 6.18] if delta.max() > v]
    if levels:
        ax[0].contour(f, tau, delta, levels=levels, colors="white", linewidths=0.9)
    ax[0].plot(f[j], tau[i], "*", color="orange", ms=12)
    ax[0].set(xlabel="Absorption multiplier", ylabel="Lifetime (ps)")
    fig.colorbar(im, ax=ax[0], label=r"$\Delta\chi^2$")
    for a, x, k, label in [
        (ax[1], f, 0, "Absorption multiplier"),
        (ax[2], tau, 1, "Lifetime (ps)"),
    ]:
        a.plot(x, delta.min(k), label="Data")
        a.plot(x, (asimov - asimov.min()).min(k), "--", label="1x Asimov")
        a.axhline(1, color="gray", lw=0.8)
        a.set(xlabel=label, ylabel=r"Profile $\Delta\chi^2$", ylim=(0, None))
        a.legend(frameon=False)
    fig.suptitle(
        "Reconstructed radius, pT and ct | "
        + ", ".join(info["periods"])
        + " | "
        + cfg["run"]["charge"]
    )
    fig.savefig(out / "lifetime_absorption_profile.pdf")
    plt.close(fig)
    fig, ax = plt.subplots(2, 1, figsize=(8, 6), layout="constrained", sharex=True)
    x = cells.cell_id.to_numpy() if "cell_id" in cells else np.arange(len(y))
    ax[0].errorbar(x, y, yerr=e, fmt="o", label="DSCB signal / WP efficiency")
    ax[0].plot(x, p[i, j], "s", mfc="none", label="Folded prediction")
    ax[0].set_ylabel("Pre-BDT signal")
    ax[1].plot(x, cells.wp_eff, "o", label="Native WP efficiency")
    for a in ax:
        a.legend(frameon=False)
    ax[1].set(
        xlabel="Reconstructed grid cell ID", ylabel="BDT efficiency", ylim=(0, 1.05)
    )
    fig.savefig(out / "cell_response_qa.pdf")
    plt.close(fig)
    info.update(
        cells=len(cells),
        raw_signal_sum=float(raw.sum()), fit_yield_sum=float(y.sum()), convention=CONVENTION,
        tau_ps=float(tau[i]),
        fraction=float(f[j]),
        chi2_min=float(z.min()),
        ndf=len(y) - len(np.unique(gr)) - 2,
        minimum_on_edge=bool(i in (0, len(tau) - 1) or j in (0, len(f) - 1)),
        period_mc_row_weights=mix.tolist(),
        charge=cfg["run"]["charge"],
        hazard_sha256=sha(s["hazard"]),
        normalization="per reconstructed pt within this charge mode",
        asimov_chi2_at_reference=float(asimov[ref]),
    )
    (out / "summary.json").write_text(json.dumps(info, indent=2, allow_nan=False))
    print(json.dumps(info, indent=2), flush=True)
