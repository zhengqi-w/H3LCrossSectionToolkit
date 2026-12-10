"""The 3-D grid is the only unit of selection, training and signal extraction."""

import argparse
import fcntl
import gzip
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from ..convention import CONVENTION, SCHEMA
from ..likelihood import mix_weights, write_scan
from ..coverage import status_plot
from .layout import CODE, Layout, cells, digest, inputs, save, settings
from .prepare import prepare
from .validate import validate

CLI = CODE.parent / "cross_section.py"


def extract(layout, c, cfg):
    from .extraction import backend, measure, response, train, working_point

    if not c["eligible"]:
        raise ValueError("Missing training class")
    entry = {}
    try:
        stage = "train"
        train(layout, c, cfg)
        stage = "backend"
        root = backend()
        stage = "wp"
        entry.update(working_point(layout, c, cfg, root))
        stage = "mass_fit"
        fit = measure(layout, c, cfg, root, entry)
        stage = "response"
        entry.update(response(layout, c, cfg))
        entry.update(fit, status="accepted")
    except Exception as e:
        if stage == "backend":
            raise
        entry.update(status=stage + "_failed", reason=str(e)[-1800:])
    save(layout.record(c), entry)
    print(c["key"], entry["status"], flush=True)


def worker(layout, c):
    if not c["eligible"] or layout.record(c).exists():
        return
    log = layout.logs / (c["key"] + ".log")
    with log.open("w") as f:
        proc = subprocess.run(
            [
                sys.executable,
                str(CLI),
                "cell",
                "--base",
                str(layout.base),
                "--cell-id",
                str(c["cell_id"]),
            ],
            stdout=f,
            stderr=subprocess.STDOUT,
        )
    with log.open("rb") as src, gzip.open(
        str(log) + ".gz", "wb", compresslevel=2
    ) as dst:
        shutil.copyfileobj(src, dst)
    log.unlink()
    if proc.returncode:
        raise RuntimeError(f"Child process {proc.returncode}: {log}.gz")
    print(c["key"], json.loads(layout.record(c).read_text())["status"], flush=True)


def scan(layout, run):
    cfg = run["config"]
    s = cfg["scan"]
    if digest(Path(s["hazard"])) != s["hazard_sha256"]:
        raise ValueError("Changed transport calibration")
    mix, info = mix_weights(cfg)
    full = []
    fits = []
    response = []
    groups = sorted({(c["pt_lo"], c["pt_hi"]) for c in run["cells"]})
    for c in run["cells"]:
        e = dict(c, in_scan=False, Nraw=None, Nraw_stat=None)
        full.append(e)
        if not c["eligible"]:
            e["status"] = (
                "empty_mc_and_sideband"
                if not (c["signal_window_mc"] or c["sideband_data"])
                else "empty_mc" if not c["signal_window_mc"] else "empty_sideband"
            )
            continue
        row = json.loads(layout.record(c).read_text())
        e.update({k: v for k, v in row.items() if k not in ("raw", "raw_err")})
        if row["status"] != "accepted":
            continue
        if row["chi2_ndf"] < 0:
            e.update(
                status="mass_fit_failed", reason="Undefined ROOT mass-fit chi2/ndf"
            )
            continue
        if not (layout.mass / (c["key"] + ".pdf")).is_file():
            raise FileNotFoundError(c["key"])
        e.update(in_scan=True, Nraw=row["raw"], Nraw_stat=row["raw_err"])
        fits.append(dict(c, **row, group=groups.index((c["pt_lo"], c["pt_hi"]))))
        with np.load(layout.transport(c)) as z:
            if (row.get("convention") != CONVENTION or str(z.get("convention")) != CONVENTION
                    or len(z["ct"]) != row["pre_mc"]):
                raise ValueError(f"Incompatible response cache: {c['key']}")
            response.append((z["ct"], z["h"], mix[z["period"]]))
    df = pd.DataFrame(full)
    df.to_csv(layout.work / "grid_status.csv", index=False, na_rep="")
    status_plot(
        df, layout.work, ", ".join(cfg["run"]["periods"]) + " | " + cfg["run"]["charge"]
    )
    fitted = pd.DataFrame(fits)
    if fitted.empty or len(fitted) <= fitted.group.nunique() + 2:
        raise ValueError("Insufficient fit-qualified cells for scan; coverage retained")
    info.update(
        workflow=SCHEMA,
        total_planned=len(full),
        attempted=int(df.eligible.sum()),
        status_counts=df.status.value_counts().to_dict(),
    )
    write_scan(cfg, layout.scan, fitted, response, mix, info)
    (layout.scan / "cell_response_qa.pdf").replace(layout.bdt / "cell_response_qa.pdf")
    with np.load(layout.scan / "scan.npz") as z:
        if not np.array_equal(
            z["cell_id"], df.loc[df.in_scan, "cell_id"]
        ) or not np.allclose(z["raw"], df.loc[df.in_scan, "Nraw"]):
            raise ValueError("Published cell IDs or yields differ from scan")
        f = z["fraction"]
        v = z["delta_chi2"].min(axis=0)
        info["profile_delta_chi2"] = {
            str(x): float(v[np.flatnonzero(f == x)[0]])
            for x in (1.0, 1.25, 1.5)
            if x in f
        }
    save(layout.scan / "summary.json", info)
    validate(layout)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "stage", choices=["dry-run", "prepare", "cell", "run", "scan", "verify"]
    )
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--config", type=Path)
    p.add_argument("--charge", choices=["both", "matter", "antimatter"])
    p.add_argument("--periods", nargs="+")
    p.add_argument("--from-audited-snapshots", type=Path)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--cell-id", type=int)
    a = p.parse_args(argv)
    layout = Layout(a.base)
    sys.path.insert(0, str(CODE / "src/python"))
    os.environ["H3L_TOOLKIT_ROOT"] = str(CODE)
    if a.stage in ("dry-run", "prepare"):
        if not a.config:
            p.error("--config required for planning or preparation")
        cfg = settings(a.config, a.periods, a.charge)
        inputs(cfg)
        if digest(Path(cfg["scan"]["hazard"])) != cfg["scan"]["hazard_sha256"]:
            raise ValueError("Hazard SHA mismatch")
        if a.stage == "dry-run":
            print(
                f"{len(list(cells(cfg)))} 3-D cells; {cfg['run']}; {layout.pre}; {layout.work}"
            )
            return
        return prepare(cfg, layout, a.from_audited_snapshots)
    if a.config or a.periods or a.charge or a.from_audited_snapshots:
        p.error("Prepared stages use the frozen preparation/run.json")
    if a.stage == "verify":
        print(json.dumps(validate(layout), indent=2))
        return
    run = layout.manifest()
    if run["schema"] != SCHEMA:
        raise ValueError("Legacy response is read-only. Prepare a fresh v2 run or use direct_scan with a new output.")
    cfg = run["config"]
    if inputs(cfg) != run["sources"]:
        raise ValueError("Changed AO2D or AnalysisResults")
    if a.stage == "cell":
        if a.cell_id is None or not 0 <= a.cell_id < len(run["cells"]):
            p.error("--cell-id outside planned grid")
        c = run["cells"][a.cell_id]
        with (layout.pre / "cells.lock").open("a") as lock:
            fcntl.lockf(lock, fcntl.LOCK_EX, 1, c["cell_id"])
            if not layout.record(c).exists():
                extract(layout, c, cfg)
        return
    with (layout.pre / "production.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if a.stage == "run":
            if a.workers < 1:
                p.error("workers must be positive")
            with ThreadPoolExecutor(max_workers=a.workers) as pool:
                list(
                    pool.map(
                        lambda c: worker(layout, c),
                        sorted(run["cells"], key=lambda c: -c["signal_window_mc"]),
                    )
                )
        scan(layout, run)
