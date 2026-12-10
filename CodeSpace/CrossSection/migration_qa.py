"""Measure migration in the *selected* G4list response, not an efficiency denominator."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd

from .grid3d.extraction import post_wp_mc
from .grid3d.layout import Layout, save


COORDS = (
    ("radius", "fGenDecRad", "fDecRad", "R (cm)"),
    ("pt", "fAbsGenPt", "fPt", "pT (GeV/c)"),
    ("ct", "fGenCt", "fCt", "ct (cm)"),
)


def audit(base, out):
    layout = Layout(base)
    run = layout.manifest()
    cfg = run["config"]
    frame = pd.read_csv(layout.work / "grid_status.csv")
    accepted = frame.loc[frame.in_scan]
    cells = {c["cell_id"]: c for c in run["cells"]}
    coords = []
    for i in accepted.cell_id:
        c = cells[i]
        status = json.loads(layout.record(c).read_text())
        m, pre, modelhash = post_wp_mc(layout, c, cfg, status, replay_data=False)
        with np.load(layout.transport(c)) as ref:
            if (
                len(m) != status["post_mc"]
                or pre != status["pre_mc"]
                or modelhash != status["model_sha256"]
                or not np.array_equal(m.fGenCt, ref["ct"])
            ):
                raise ValueError(
                    f"Post-WP response differs from the frozen nominal rows: {i}"
                )
        fields = {}
        for var, g, r, _ in COORDS:
            x, y = m[g].to_numpy(float), m[r].to_numpy(float)
            lo, hi = c[var + "_lo"], c[var + "_hi"]
            if not np.all(np.isfinite(x)) or not np.all((y > lo) & (y < hi)):
                raise ValueError(c["key"])
            fields[g] = x
            fields[r] = y
            fields["same_" + var] = (x > lo) & (x < hi)
        coords.append(pd.DataFrame(dict(fields, reco_cell=i)))
    d = pd.concat(coords, ignore_index=True)
    # Same strict geometry as reconstructed candidates, retaining rows outside all truth bins.
    truth_id = np.full(len(d), -1)
    for c in cells.values():
        k = np.ones(len(d), bool)
        for name, g, _, _ in COORDS:
            k &= (d[g].to_numpy() > c[name + "_lo"]) & (
                d[g].to_numpy() < c[name + "_hi"]
            )
        if (truth_id[k] != -1).any():
            raise ValueError("Ambiguous truth cell assignment")
        truth_id[k] = c["cell_id"]
    same = truth_id == d.reco_cell
    if not np.array_equal(same, d[["same_" + x[0] for x in COORDS]].all(axis=1)):
        raise ValueError("Inconsistent migration count")
    o = Path(out)
    o.mkdir(parents=True, exist_ok=True)
    summary = dict(
        scope="Conditional on accepted reconstructed cells and their frozen WP. Not an acceptance/efficiency matrix.",
        selected=len(d),
        cells=len(accepted),
        same_3d=int(same.sum()),
        outside_truth_grid=int(np.sum(truth_id < 0)),
        same_1d={v: int(d["same_" + v].sum()) for v, _, _, _ in COORDS},
        response_verified_against_nominal_records=True,
    )
    save(o / "migration.json", summary)
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.25), layout="constrained")
    for ax, (v, g, r, label) in zip(axs, COORDS):
        lo = min(c[v + "_lo"] for c in cells.values())
        hi = max(c[v + "_hi"] for c in cells.values())
        edges = np.linspace(lo, hi, 130)
        h, _, _ = np.histogram2d(d[g], d[r], bins=(edges, edges))
        im = ax.pcolormesh(
            edges,
            edges,
            np.ma.masked_less(h.T, 1),
            norm=LogNorm(vmin=1, vmax=h.max()),
            cmap="viridis",
            rasterized=True,
        )
        ax.plot([lo, hi], [lo, hi], ":", lw=0.7, color="#b74832")
        ax.set(
            xlabel="Generated " + label,
            ylabel="Reconstructed " + label,
            aspect="equal",
            title=f"{100*summary['same_1d'][v]/len(d):.1f}% in same {v} interval",
        )
        fig.colorbar(im, ax=ax, shrink=0.70, label="Selected rows")
    fig.suptitle(
        f"LHC25 G4list | both charges | post-WP | {100*same.mean():.1f}% remain in the same 3-D cell"
    )
    fig.savefig(o / "gen_reco_migration.pdf")
    plt.close(fig)
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    audit(a.base, a.out)
