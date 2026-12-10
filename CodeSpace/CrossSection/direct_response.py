"""Read-only replay of the accepted LHC25 production; no hazard or AO2D access."""

import json

import numpy as np
import pandas as pd

from .direct_templates import M, require, truth_bin
from .direct_axes import COARSE
from .convention import SCHEMA
from .grid3d.validate import validate
from .geometry import sha
from .grid3d.layout import Layout

PID = "LHC25_PbPb_pass1"
GRID_SHA = "7bb4c0ff8252a01d48a96f849f44973fcf9082704dbf3e6ba14677c05f8ad103"
RUN_SHA = "af8fa15eb4470f05e91b6256c27e9520cb5071f5608ebc46448232ffd7106a81"


def frozen_grid(base):
    lay = Layout(base)
    path = lay.work / "grid_status.csv"
    run = lay.manifest()
    if run["schema"] == SCHEMA:
        validate(lay)
    elif run["schema"] == "rad_pt_ct/1":
        require(sha(path) == GRID_SHA and sha(lay.pre / "run.json") == RUN_SHA,
                "Only the SHA-pinned legacy LHC25 mass fits can be reused")
    else:
        raise ValueError("Unsupported source schema")
    cfg = run["config"]
    require(cfg["run"]["periods"] == [PID] and
            cfg["run"]["charge"] == "both" and "G4list" in run["sources"][PID]["mc_path"][0]
            and cfg["scan"]["gen_abs_y_max"] == 1, "Wrong period, charge or MC")
    grid = pd.read_csv(path)
    active = grid[grid.in_scan].copy()
    require(len(active) > 0 and grid.in_scan.equals(grid.status.eq("accepted")) and
            active.key.is_unique and active.cell_id.is_unique and
            grid.key.tolist() == [c["key"] for c in run["cells"]], "Frozen cells differ")
    with np.load(lay.scan / "scan.npz", allow_pickle=False) as z:
        for item, field in (("cell_id", "cell_id"), ("raw", "Nraw"), ("raw_err", "Nraw_stat")):
            np.testing.assert_allclose(z[item], active[field], rtol=1e-12, atol=0)
    return lay, cfg, grid, active


def replay(lay, cfg, c, grid=COARSE):
    from .grid3d.extraction import reco_mc

    rec = json.loads(lay.record(c).read_text())
    require(rec["status"] == "accepted" and rec["model_sha256"] == c["model_sha256"]
            and rec["score"] == c["score"] and np.isclose(rec["wp_eff"], c["wp_eff"], rtol=1e-12) and
            np.allclose([rec["raw"], rec["raw_err"]], [c["Nraw"], c["Nraw_stat"]], rtol=1e-12),
            f"Changed record/model for {c['key']}")
    m = reco_mc(lay, c, cfg)
    require(len(m) == rec["pre_mc"] == c["pre_mc"], "Changed common preselection count")
    for field, key in (("fDecRad", "radius"), ("fPt", "pt"), ("fCt", "ct")):
        require(((m[field] > c[key+"_lo"]) & (m[field] < c[key+"_hi"])).all(),
                f"Reconstructed cell mismatch: {c['key']}")
    ct, pt, r, eta = (m[k].to_numpy(float) for k in ("fGenCt", "fAbsGenPt", "fGenDecRad", "fGenEta"))
    q = (m.fGenPt.to_numpy() < 0).astype(int)
    period = m.fPeriodIndex.to_numpy() if "fPeriodIndex" in m else np.zeros(len(m), int)
    require(np.all(period == 0), "Unexpected MC period")
    require(np.array_equal(q == 0, m.fIsMatter.astype(bool)) and
            np.array_equal(pt, np.abs(m.fGenPt)) and
            np.all(abs(np.arcsinh(pt * np.sinh(eta) / np.hypot(pt, M))) < 1),
            f"Invalid generated charge/pT/y: {c['key']}")
    require(np.all(np.isfinite(ct) & (ct >= 0)), "Invalid generated lifetime")
    return truth_bin(q, pt, r, ct, grid), ct
