"""Canonical 3-D identity, selected data sources and on-disk contracts."""

import json
import os
import re
from pathlib import Path

import yaml

from ..geometry import geometries, load_config, sha as digest

CODE = Path(__file__).resolve().parents[2]


def save(path, obj):
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False))
    tmp.replace(path)


def settings(path, periods=None, charge=None):
    cfg = load_config(path, charge, periods)
    modules = CODE / "configs/modules"

    def read(p):
        return yaml.safe_load(p.read_text())

    tr = dict(read(modules / "training.yaml")["training"])
    tr.update(read(CODE / "configs/calibrations.yaml")["training"])
    spec = cfg.pop("extraction", {})
    if set(spec) - {"training", "working_point", "mass", "fit"}:
        raise ValueError("Unknown extraction settings")
    overrides = dict(spec.get("training", {}))
    tr["hyperparams"].update(overrides.pop("hyperparams", {}))
    tr.update(overrides)
    tr["hyperparams"]["n_jobs"] = 1
    common = read(modules / "common.yaml")
    wp = dict(
        read(modules / "working_point.yaml")["working_point"],
        **common["compatibility"]["preprocess"]["wp"],
    )
    wp.update(spec.get("working_point", {}))
    params = {
        k: v
        for k, v in common["common"]["parameters"].items()
        if k.startswith("mass_") or k == "sigma_range_mc_to_data"
    }
    params.update(spec.get("mass", {}))
    cfg.update(training=tr, wp=wp, mass=params, fit=spec.get("fit", {}))
    if (
        tr.get("use_training_overrides")
        or not tr["use_calibrated_tpc_nsigma"]
        or not tr["use_calibrated_its_nsigma"]
    ):
        raise ValueError(
            "3-D selection requires explicit calibrated training; legacy overrides not supported"
        )
    return cfg


def cells(cfg):
    tag = "_".join(cfg["run"]["periods"]) + "_" + cfg["run"]["charge"]
    if not re.fullmatch(r"[\w-]+", tag):
        raise ValueError("Invalid period/charge name")
    seen = set()
    for i, (_, row) in enumerate(geometries(cfg)):
        label = (
            f"g{i:03d}_R_{row['radius_lo']:g}_{row['radius_hi']:g}_{row['label']}_{tag}"
        )
        if label in seen:
            raise ValueError("Duplicate cell identity")
        seen.add(label)
        yield dict(row, cell_id=i, key=label)


def inputs(cfg):
    return {
        p: {
            k: [
                str(Path(f).resolve()),
                Path(f).stat().st_size,
                Path(f).stat().st_mtime_ns,
            ]
            for k, f in cfg["datasets"][p].items()
            if k in ("data_path", "mc_path", "analysisresults_path")
        }
        for p in cfg["run"]["periods"]
    }


class Layout:
    def __init__(self, base):
        self.base = Path(base).resolve()
        self.pre = self.base / "preparation"
        self.work = self.base / "work"
        self.snap = self.pre / "SnapshotsData"
        self.models = self.pre / "Models"
        self.wp = self.pre / "WorkingPoints"
        self.trainqa = self.pre / "TrainingQA"
        self.wpqa = self.wp / "QA"
        self.logs = self.pre / "Logs"
        self.records = self.pre / "Records"
        self.mass = self.work / "MassFits"
        self.bdt = self.work / "BDT"
        self.scan = self.work / "Scan"

    def create(self):
        for p in (
            self.snap,
            self.models,
            self.wpqa,
            self.trainqa,
            self.logs,
            self.records,
            self.mass,
            self.bdt,
            self.scan,
        ):
            p.mkdir(parents=True, exist_ok=True)

    def sample(self, c, kind):
        return self.snap / f"{kind}_{c['key']}.root"

    def record(self, c):
        return self.records / (c["key"] + ".json")

    def transport(self, c):
        return self.records / (c["key"] + ".npz")

    def manifest(self):
        return json.loads((self.pre / "run.json").read_text())
