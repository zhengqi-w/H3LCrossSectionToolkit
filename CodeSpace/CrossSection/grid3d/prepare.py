"""Split calibrated AO2Ds on the original three reconstructed coordinates."""

import json
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import uproot

from ..convention import SCHEMA
from ..geometry import EXTRA
from .layout import cells, digest, inputs, save

TREES = {"data": "O2hypcands", "mc": "O2mchypcands"}


def count(file, kind, c, window, charge):
    n = 0
    with uproot.open(file) as root:
        tree = root[TREES[kind]]
        for a in tree.iterate(
            ["fMassH3L", "fDecRad", "fPt", "fCt", "fIsMatter"],
            library="np",
            step_size="16 MB",
        ):
            for name, prefix in [("fPt", "pt"), ("fCt", "ct"), ("fDecRad", "radius")]:
                if not np.all(
                    (a[name] > c[prefix + "_lo"]) & (a[name] < c[prefix + "_hi"])
                ):
                    raise ValueError(f"Wrong {name} in {file}")
            if charge != "both" and not np.all(
                a["fIsMatter"].astype(bool) == (charge == "matter")
            ):
                raise ValueError(f"Wrong charge in {file}")
            m = a["fMassH3L"]
            lo, hi = window
            n += np.count_nonzero(
                (m < lo) | (m > hi) if kind == "data" else (m > lo) & (m < hi)
            )
    return int(n)


def import_verified(cfg, layout, rows, source):
    # Import only unscored, audited ROOT payloads. Never consume old models or fits.
    original = json.loads((source / "config.json").read_text())
    old = json.loads((source / "prepared.json").read_text())
    if any(original[k] != cfg[k] for k in ("grid", "run", "datasets", "scan")) or len(
        rows
    ) != len(old["cells"]):
        raise ValueError("Incompatible snapshot campaign")
    stamps = inputs(cfg)
    if len(stamps) != 1 or old["sources"] != next(iter(stamps.values())):
        raise ValueError("Input files changed")
    for c, prev in zip(rows, old["cells"]):
        if any(
            c[k] != prev[k]
            for k in (
                "cell_id",
                "radius_lo",
                "radius_hi",
                "pt_lo",
                "pt_hi",
                "ct_lo",
                "ct_hi",
            )
        ):
            raise ValueError("Changed 3-D cell")
        c.update(
            {k: prev[k] for k in ("sideband_data", "signal_window_mc", "eligible")}
        )
        if not c["eligible"]:
            continue
        for kind, n in [("data", "sideband_data"), ("mc", "signal_window_mc")]:
            src = source / "snapshots" / f"{c['cell_id']:03d}" / (kind + ".root")
            if (
                digest(src) != prev[kind + "_sha256"]
                or count(
                    src,
                    kind,
                    c,
                    cfg["training"]["side_band_edges"],
                    cfg["run"]["charge"],
                )
                != c[n]
            ):
                raise ValueError(f'Invalid cached {kind} for {c["key"]}')
            shutil.copyfile(src, layout.sample(c, kind))


def split(cfg, layout, rows):
    import ROOT
    from h3l_toolkit.training.calibration import CalibrationMixin
    from h3l_toolkit.training.snapshots import SnapshotMixin
    from .layout import CODE

    class Frames(CalibrationMixin):
        _load_all_trees_to_chain = staticmethod(SnapshotMixin._load_all_trees_to_chain)
        make = SnapshotMixin._make_ready_rdf

    frames = Frames()
    frames._opened_files = []
    frames._chains = []
    for k in (
        "use_calibrated_tpc_nsigma",
        "use_calibrated_its_nsigma",
        "calibrated_tpc_nsigma",
        "calibrated_its_nsigma",
    ):
        setattr(frames, k, cfg["training"][k])
    os.environ["H3L_TOOLKIT_ROOT"] = str(CODE)
    frames._declare_its_helpers()
    lo, hi = cfg["scan"]["centrality"]
    charge = cfg["run"]["charge"]
    periods = cfg["run"]["periods"]
    tr = cfg["training"]
    opt = ROOT.RDF.RSnapshotOptions()
    opt.fLazy = True
    with tempfile.TemporaryDirectory(dir=layout.pre) as tmp:
        for kind, tree in TREES.items():
            cols = list(
                dict.fromkeys(
                    tr["training_variables"]
                    + tr["extra_vars_save_" + kind]
                    + (EXTRA if kind == "mc" else [])
                    + ["fPt", "fCt", "fDecRad", "fMassH3L", "fIsMatter", "fPeriodIndex"]
                )
            )
            for idx, period in enumerate(periods):
                df = frames.make(
                    cfg["datasets"][period][kind + "_path"], tree, kind == "mc", period
                )
                df = df.Filter(
                    f"fCentralityFT0C >= {lo} && fCentralityFT0C < {hi} && abs(fNSigmaITSHe3)<5"
                )
                if kind == "mc":
                    df = df.Filter("fIsReco == 1")
                if charge != "both":
                    df = df.Filter("fIsMatter" if charge == "matter" else "!fIsMatter")
                df = df.Define("fPeriodIndex", str(idx))
                jobs = []
                rad = {}
                pt = {}
                for c in rows:
                    r = c["radius_lo"], c["radius_hi"]
                    p = c["pt_lo"], c["pt_hi"]
                    if r not in rad:
                        rad[r] = df.Filter(f"fDecRad>{r[0]} && fDecRad<{r[1]}")
                    if (r, p) not in pt:
                        pt[r, p] = rad[r].Filter(f"fPt>{p[0]} && fPt<{p[1]}")
                    dst = (
                        layout.sample(c, kind)
                        if len(periods) == 1
                        else Path(tmp) / f"{idx}_{kind}_{c['cell_id']}.root"
                    )
                    jobs.append(
                        pt[r, p]
                        .Filter(f"fCt>{c['ct_lo']} && fCt<{c['ct_hi']}")
                        .Snapshot(tree, str(dst), cols, opt)
                    )
                for action in jobs:
                    action.GetValue()
                del jobs
            for c in rows:
                dst = layout.sample(c, kind)
                if len(periods) > 1:
                    merger = ROOT.TFileMerger()
                    merger.OutputFile(str(dst), "RECREATE")
                    for i in range(len(periods)):
                        merger.AddFile(
                            str(Path(tmp) / f"{i}_{kind}_{c['cell_id']}.root")
                        )
                    if not merger.Merge():
                        raise RuntimeError(f"Cannot merge {dst}")
                c["sideband_data" if kind == "data" else "signal_window_mc"] = count(
                    dst, kind, c, tr["side_band_edges"], charge
                )
    for c in rows:
        c["eligible"] = bool(c["sideband_data"] and c["signal_window_mc"])
        if not c["eligible"]:
            for kind in TREES:
                layout.sample(c, kind).unlink()


def prepare(cfg, layout, source=None):
    if layout.base.exists() and any(layout.base.iterdir()):
        raise FileExistsError("Use an empty 3-D production directory")
    layout.create()
    rows = list(cells(cfg))
    stamps = inputs(cfg)
    if source:
        import_verified(cfg, layout, rows, source)
    else:
        split(cfg, layout, rows)
    save(
        layout.pre / "run.json",
        dict(schema=SCHEMA, config=cfg, sources=stamps, cells=rows),
    )
    print(
        f"3-D grid: {len(rows)}, with both training classes: {sum(c['eligible'] for c in rows)}",
        flush=True,
    )
