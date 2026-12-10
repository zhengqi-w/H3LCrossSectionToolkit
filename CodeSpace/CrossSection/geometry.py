"""Validated input configuration and unpooled three-dimensional cells."""

import csv
import hashlib
import math
import os
from pathlib import Path
import re

import yaml

FLAGS = ["fIsReco", "fIsTwoBodyDecay", "fIsSurvEvSel", "fIsRecoMCCollision"]
EXTRA = [
    "fCentralityFT0C",
    "fPt",
    "fDecRad",
    "fCt",
    "fMassH3L",
    "fIsMatter",
    "fAbsGenPt",
    "fGenPt",
    "fGenEta",
    "fGenCt",
    "fGenDecRad",
    "fAvgClusterSizeHe",
    "fNSigmaITSHe3",
    *FLAGS,
]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()


def edges(seq):
    if (
        not isinstance(seq, list)
        or len(seq) < 2
        or not all(math.isfinite(x) for x in seq)
        or not all(a < b for a, b in zip(seq, seq[1:]))
    ):
        raise ValueError(f"Invalid edges: {seq}")
    return seq


def expand_grid(grid, folder, charge):
    if isinstance(grid, list):
        return grid
    if set(grid) == {"pt_edges", "ct_edges_by_pt", "radius_edges"}:
        p, r = (edges(grid[k]) for k in ("pt_edges", "radius_edges"))
        ct = [edges(e) for e in grid["ct_edges_by_pt"]]
        if len(ct) != len(p) - 1:
            raise ValueError("One ct axis per pT group required")
        return [
            dict(radius=[a, b], pt_bins=p, ct_bins_by_pt=ct) for a, b in zip(r, r[1:])
        ]
    if set(grid) == {"pt_edges", "ct_edges", "radius_edges"}:
        p, c, r = (edges(grid[k]) for k in ("pt_edges", "ct_edges", "radius_edges"))
        return [
            dict(radius=[a, b], pt_bins=p, ct_bins_by_pt=[c for _ in p[1:]])
            for a, b in zip(r, r[1:])
        ]
    if set(grid) != {"cells_csv"}:
        raise ValueError("Supply pt_edges, ct_edges, radius_edges or a cells_csv")
    with (folder / grid["cells_csv"]).open() as f:
        table = list(csv.DictReader(f))
    bands = {}
    for item in table:
        if "charge" in item and item["charge"] != charge:
            continue
        cols = [
            float(item[k])
            for k in ("radius_lo", "radius_hi", "pt_lo", "pt_hi", "ct_lo", "ct_hi")
        ]
        bands.setdefault(tuple(cols[:4]), []).append(tuple(cols[4:]))
    result = []
    for (rl, rh, pl, ph), ct in sorted(bands.items()):
        intervals = sorted(ct)
        chain = []
        for a, b in intervals:
            edges([a, b])
            if chain and a < chain[-1]:
                raise ValueError("Overlapping or duplicated ct cells")
            if chain and a != chain[-1]:
                result.append(
                    dict(radius=[rl, rh], pt_bins=[pl, ph], ct_bins_by_pt=[chain])
                )
                chain = []
            if not chain:
                chain = [a]
            chain.append(b)
        result.append(dict(radius=[rl, rh], pt_bins=[pl, ph], ct_bins_by_pt=[chain]))
    return result


def geometries(cfg):
    for i, g in enumerate(cfg["grid"]):
        for j, (pl, ph) in enumerate(zip(g["pt_bins"], g["pt_bins"][1:])):
            c = g["ct_bins_by_pt"][j]
            for cl, ch in zip(c, c[1:]):
                yield i, dict(
                    radius_lo=g["radius"][0],
                    radius_hi=g["radius"][1],
                    pt_lo=pl,
                    pt_hi=ph,
                    ct_lo=cl,
                    ct_hi=ch,
                    label=f"pt_{pl:g}_{ph:g}_ct_{cl:g}_{ch:g}",
                )


def read_yaml(path, seen=()):
    path = path.resolve()
    if path in seen:
        raise ValueError("Configuration inheritance cycle")
    raw = os.path.expandvars(path.read_text())
    if "${" in raw:
        raise ValueError(
            "Unset configuration environment variable: "
            + str(re.findall(r"\$\{[^}]+\}", raw))
        )
    cfg = yaml.safe_load(raw)
    parent = cfg.pop("extends", None)
    if parent:
        base = read_yaml(path.parent / parent, (*seen, path))

        def merge(a, b):
            for key, x in b.items():
                if isinstance(x, dict) and isinstance(a.get(key), dict):
                    merge(a[key], x)
                else:
                    a[key] = x

        merge(base, cfg)
        return base
    return cfg


def load_config(path, charge=None, periods=None):
    cfg = read_yaml(path)
    run = cfg["run"]
    if charge:
        run["charge"] = charge
    if periods:
        run["periods"] = periods
    ps = run["periods"]
    if not ps or len(set(ps)) != len(ps) or not set(ps) <= cfg["datasets"].keys():
        raise ValueError("Missing or duplicate selected period")
    if run["charge"] not in ("matter", "antimatter", "both"):
        raise ValueError("Invalid charge")
    cfg["grid"] = expand_grid(cfg["grid"], path.parent, run["charge"])
    if not cfg["grid"]:
        raise ValueError("No cells for this charge: supply a charge-matched grid")
    seen = []
    for g in cfg["grid"]:
        r = edges(g["radius"])
        p = edges(g["pt_bins"])
        if len(r) != 2 or len(g["ct_bins_by_pt"]) != len(p) - 1:
            raise ValueError("Invalid grid")
        for ct in g["ct_bins_by_pt"]:
            edges(ct)
    for _, cell in geometries(cfg):
        a, b, r, s, c, d = (
            cell[k]
            for k in ("pt_lo", "pt_hi", "radius_lo", "radius_hi", "ct_lo", "ct_hi")
        )
        for pl, ph, rl, rh, cl, ch in seen:
            if max(a, pl) < min(b, ph) and (
                (a, b) != (pl, ph)
                or (max(r, rl) < min(s, rh) and max(c, cl) < min(d, ch))
            ):
                raise ValueError(
                    "Overlapping cells or inconsistent pT normalization groups"
                )
        seen.append((a, b, r, s, c, d))
    return cfg
