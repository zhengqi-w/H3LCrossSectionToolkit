"""Validate a published production without needing the original Farm AO2Ds."""

import json

import numpy as np
import pandas as pd

from ..convention import CONVENTION, SCHEMA, fit_inputs


def validate(layout):
    manifest = layout.manifest()
    cells = manifest["cells"]
    if {p.name for p in layout.base.iterdir()} != {"preparation", "work"}:
        raise ValueError("Unexpected top-level artifacts")
    df = pd.read_csv(layout.work / "grid_status.csv")
    ok = df.status.eq("accepted")
    if (
        df.cell_id.tolist() != list(range(len(cells)))
        or df.key.tolist() != [c["key"] for c in cells]
        or df.key.duplicated().any()
        or not df.in_scan.equals(ok)
        or not df.eligible.equals((df.sideband_data > 0) & (df.signal_window_mc > 0))
        or not (~df.eligible).equals(df.status.str.startswith("empty_"))
    ):
        raise ValueError("Inconsistent grid coverage")
    if (
        not df.loc[~ok, ["Nraw", "Nraw_stat"]].isna().all().all()
        or not np.isfinite(df.loc[ok, ["Nraw", "Nraw_stat"]]).all().all()
        or (df.loc[ok, ["Nraw", "Nraw_stat"]] <= 0).any().any()
        or not df.loc[ok, ["data_fit_reliable", "mc_fit_reliable"]].eq(True).all().all()
        or not (df.loc[ok, "chi2_ndf"] >= 0).all()
    ):
        raise ValueError("Missing yield or QA policy violated")
    active = [c for c in cells if c["eligible"]]
    expected = {layout.sample(c, k) for c in active for k in ("mc", "data")}
    if set(layout.snap.glob("*.root")) != expected or any(
        p.parent != layout.snap for p in layout.base.rglob("data_g*.root")
    ):
        raise ValueError("Missing or duplicated snapshots")
    if any(not layout.record(c).is_file() for c in active):
        raise ValueError("Missing terminal stage record")
    stats = json.loads((layout.scan / "summary.json").read_text())
    fit = df[ok]
    if stats["status_counts"] != df.status.value_counts().to_dict() or stats[
        "cells"
    ] != len(fit):
        raise ValueError("Summary disagrees with grid")
    with np.load(layout.scan / "scan.npz") as z:
        if manifest["schema"] == SCHEMA:
            y, err = fit_inputs(fit.Nraw, fit.Nraw_stat, fit.wp_eff)
            if (stats.get("convention") != CONVENTION or str(z.get("convention")) != CONVENTION
                    or not np.allclose(z["fit_yield"], y) or not np.allclose(z["fit_yield_stat"], err)
                    or not np.allclose(z["wp_eff"], fit.wp_eff)):
                raise ValueError("Inconsistent reco-only scan convention")
        elif manifest["schema"] != "rad_pt_ct/1":
            raise ValueError("Unknown production schema")
        if (
            not np.array_equal(z["cell_id"], fit.cell_id)
            or not np.allclose(z["raw"], fit.Nraw)
            or not np.allclose(z["raw_err"], fit.Nraw_stat)
            or not np.isfinite(z["chi2"]).all()
            or not np.allclose(z["delta_chi2"], z["chi2"] - z["chi2"].min())
        ):
            raise ValueError("Scan arrays do not match QA-passing grid")
    for p in [layout.mass / (k + ".pdf") for k in fit.key] + [
        layout.scan / "lifetime_absorption_profile.pdf",
        layout.work / "grid_coverage.pdf",
        layout.bdt / "cell_response_qa.pdf",
    ]:
        with p.open("rb") as f:
            if f.read(5) != b"%PDF-":
                raise ValueError(f"Invalid PDF: {p}")
            f.seek(-128, 2)
            if b"%%EOF" not in f.read():
                raise ValueError(f"Truncated PDF: {p}")
    return stats
