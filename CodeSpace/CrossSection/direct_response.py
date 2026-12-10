"""Read-only replay of the accepted LHC25 production; no hazard or AO2D access."""

import json

import numpy as np
import pandas as pd

from .direct_templates import M, require, truth_bin
from .direct_axes import COARSE
from .geometry import sha
from .grid3d.layout import Layout

PID = "LHC25_PbPb_pass1"
GRID_SHA = "7bb4c0ff8252a01d48a96f849f44973fcf9082704dbf3e6ba14677c05f8ad103"
RUN_SHA = "af8fa15eb4470f05e91b6256c27e9520cb5071f5608ebc46448232ffd7106a81"


def frozen_grid(base):
    lay = Layout(base)
    path = lay.work / "grid_status.csv"
    require(sha(path) == GRID_SHA and sha(lay.pre / "run.json") == RUN_SHA,
            "Not the frozen 120-cell run (grid_status.csv or run.json SHA mismatch)")
    run = lay.manifest()
    cfg = run["config"]
    require(run["schema"] == "rad_pt_ct/1" and cfg["run"]["periods"] == [PID] and
            cfg["run"]["charge"] == "both" and "G4list" in run["sources"][PID]["mc_path"][0]
            and cfg["scan"]["gen_abs_y_max"] == 1, "Wrong period, charge or MC")
    grid = pd.read_csv(path)
    active = grid[grid.in_scan].copy()
    require(len(active) == 120 and grid.in_scan.equals(grid.status.eq("accepted")) and
            active.key.is_unique and active.cell_id.is_unique and
            grid.key.tolist() == [c["key"] for c in run["cells"]], "Frozen cells differ")
    with np.load(lay.scan / "scan.npz", allow_pickle=False) as z:
        for item, field in (("cell_id", "cell_id"), ("raw", "Nraw"), ("raw_err", "Nraw_stat")):
            np.testing.assert_allclose(z[item], active[field], rtol=1e-12, atol=0)
    return lay, cfg, grid, active


def replay(lay, cfg, c, grid=COARSE):
    from .grid3d.extraction import post_wp_mc

    rec = json.loads(lay.record(c).read_text())
    require(rec["status"] == "accepted" and rec["model_sha256"] == c["model_sha256"]
            and rec["score"] == c["score"] and rec["post_mc"] == c["post_mc"] and
            np.allclose([rec["raw"], rec["raw_err"]], [c["Nraw"], c["Nraw_stat"]], rtol=1e-12),
            f"Changed record/model for {c['key']}")
    m, pre, digest = post_wp_mc(lay, c, cfg, rec, replay_data=False)
    require(pre == rec["pre_mc"] and digest == c["model_sha256"], "Changed pre-WP count/model")
    for field, key in (("fDecRad", "radius"), ("fPt", "pt"), ("fCt", "ct")):
        require(((m[field] > c[key+"_lo"]) & (m[field] < c[key+"_hi"])).all(),
                f"Reconstructed cell mismatch: {c['key']}")
    ct, pt, r, eta = (m[k].to_numpy(float) for k in ("fGenCt", "fAbsGenPt", "fGenDecRad", "fGenEta"))
    q = (m.fGenPt.to_numpy() < 0).astype(int)
    period = m.fPeriodIndex.to_numpy() if "fPeriodIndex" in m else np.zeros(len(m), int)
    with np.load(lay.transport(c), allow_pickle=False) as old:
        require(len(m) == rec["post_mc"] and np.array_equal(ct, old["ct"]) and
                np.array_equal(period, old["period"]) and np.all(period == 0),
                f"Post-WP rows changed: {c['key']}")
    require(np.array_equal(q == 0, m.fIsMatter.astype(bool)) and
            np.array_equal(pt, np.abs(m.fGenPt)) and
            np.all(abs(np.arcsinh(pt * np.sinh(eta) / np.hypot(pt, M))) < 1),
            f"Invalid generated charge/pT/y: {c['key']}")
    require(np.all(np.isfinite(ct) & (ct >= 0)), "Invalid generated lifetime")
    return truth_bin(q, pt, r, ct, grid), ct
