"""Repository-local static preflight; this deliberately does not import ROOT."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from .config import ConfigError, combined_path
from .ratio_inputs import CHARGE_PATH_KEYS, charge_configs, is_charge_ratio


MODES = {"pt_ct", "rad_ct", "cen_pt", "pt_ct_single", "pt_single", "ct_single",
         "bdt_spectrum", "topology_spectrum"}
STAGES = ("train", "wp", "analysis")
MODE_KEYS = ("training_mode", "wp_mode", "analysis_mode")


def normalize_mode(value: str) -> str:
    mode = value.lower().replace("-", "_")
    return {"ptct": "pt_ct", "radct": "rad_ct", "decayradiusct": "rad_ct",
            "decay_radius_ct": "rad_ct", "cenpt": "cen_pt", "ptctsingle": "pt_ct_single",
            "ptsingle": "pt_single", "ctsingle": "ct_single"}.get(mode, mode)


def modes(config: dict) -> dict[str, str]:
    execution = config.get("execution", {})
    return {k: normalize_mode(execution.get(k, "ct_single")) for k in MODE_KEYS}


def stages(stage: str) -> tuple[str, ...]:
    return STAGES if stage == "all" else (stage,)


def active_input_paths(config: dict, stage: str) -> list[tuple[str, str]]:
    common = config.get("common", {})
    paths = common.get("path", {})
    execution = config.get("execution", {})
    selected = stages(stage)
    required = []
    keys = ("data_path", "mc_path") if "train" in selected else ("mc_path",)
    if "wp" in selected or "analysis" in selected:
        keys += ("analysisresults_path",)
    if execution.get("combine_period"):
        for i, period in enumerate(common.get("periods", [])):
            if isinstance(period, dict):
                required.extend((f"common.periods[{i}].{k}", period.get(k, "")) for k in keys)
    else:
        required.extend((f"common.path.{k}", paths.get(k, "")) for k in keys)
    if "wp" in selected or "analysis" in selected:
        for key in ("mc_file_for_absorption", "spectrum_file", "event_signal_loss_file"):
            if paths.get(key):
                required.append((f"common.path.{key}", paths[key]))
    return required


def check_config(config: dict, stage: str, *, check_paths: bool = False) -> dict[str, Any]:
    if is_charge_ratio(config):
        return _check_charge_ratio(config, stage, check_paths=check_paths)
    errors: list[str] = []
    warnings: list[str] = []
    for key in ("common", "execution", "preprocess", "analysis", "checks", "output"):
        if not isinstance(config.get(key), dict):
            errors.append(f"{key} must be an object")
    if errors:
        return {"errors": errors, "warnings": warnings}
    execution = config["execution"]
    common = config["common"]
    paths = common.get("path", {})
    bins = common.get("binning", {})
    if not isinstance(paths, dict) or not isinstance(bins, dict):
        return {"errors": ["common.path and common.binning must be objects"], "warnings": warnings}
    routed = {}
    for key in MODE_KEYS:
        value = execution.get(key, "ct_single")
        if not isinstance(value, str) or normalize_mode(value) not in MODES:
            errors.append(f"unsupported execution.{key}: {value!r}")
        else:
            routed[key] = normalize_mode(value)
    if stage == "all" and len(set(routed.values())) > 1:
        warnings.append("all stages route different modes; upstream bin coverage must match")
    for key in ("combine_period", "mc_closure_test", "flat_combined_output"):
        if key in execution and not isinstance(execution[key], bool):
            errors.append(f"execution.{key} must be boolean")

    def check_edges(edges: Any, label: str) -> None:
        if not isinstance(edges, list) or len(edges) < 2:
            errors.append(f"{label} needs at least two edges")
        elif not all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) for x in edges):
            errors.append(f"{label} edges must be finite numbers")
        elif any(b <= a for a, b in zip(edges, edges[1:])):
            errors.append(f"{label} edges must be strictly increasing")

    for key in ("cen_bins", "pt_bins", "rad_bins", "ct_bins_single", "pt_bins_single"):
        if key in bins:
            check_edges(bins[key], f"common.binning.{key}")
    for outer, per_outer in (("cen_bins", "pt_bins_by_centrality"),
                             ("pt_bins", "ct_bins_by_pt"), ("rad_bins", "ct_bins_by_rad")):
        if outer not in bins or per_outer not in bins:
            continue
        edges, rows = bins[outer], bins[per_outer]
        if not isinstance(edges, list) or not isinstance(rows, list) or len(rows) != len(edges) - 1:
            errors.append(f"common.binning.{per_outer} length must equal len({outer}) - 1")
        if isinstance(rows, list):
            for i, row in enumerate(rows):
                check_edges(row, f"common.binning.{per_outer}[{i}]")
    periods = common.get("periods", [])
    if execution.get("combine_period"):
        if not isinstance(periods, list) or not periods:
            errors.append("combine_period=true requires non-empty common.periods; no fallback is allowed")
        elif not all(isinstance(p, dict) for p in periods):
            errors.append("each common.periods entry must be an object")
    if common.get("selection", {}).get("mc_acceptance_require_two_body", True) is False:
        warnings.append("two-body MC acceptance requirement is explicitly disabled")
    if execution.get("mc_closure_test"):
        warnings.append("MC closure: verify pseudo-data, acceptance input, normalization, and output tag")

    if not errors:
        inputs = active_input_paths(config, stage)
        selected = stages(stage)
        if "train" not in selected:
            for key in ("snapshot_dir", "model_dir") if stage == "wp" else ("snapshot_dir", "wp_dir"):
                if routed.get("analysis_mode") == "topology_spectrum" and key == "wp_dir":
                    continue
                raw = paths.get(key, "")
                inputs.append((f"common.path.{key}", str(combined_path(config, raw, snapshot=key == "snapshot_dir"))
                               if isinstance(raw, str) and raw else ""))
        for label, raw in inputs:
            if not isinstance(raw, str) or not raw:
                errors.append(f"{label} is empty")
            elif check_paths and "://" not in raw and not Path(raw).exists():
                errors.append(f"{label} does not exist: {raw}")
    return {"errors": errors, "warnings": warnings, "modes": routed,
            "period_strategy": "combined" if execution.get("combine_period") else "single",
            "validation_level": "routing-and-file-presence" if check_paths else "routing-only"}


def _check_charge_ratio(config: dict, stage: str, *, check_paths: bool) -> dict[str, Any]:
    try:
        children = charge_configs(config, stage=stage)
    except ConfigError as exc:
        return {"errors": [str(exc)], "warnings": []}
    errors, warnings, species = [], [], {}
    for charge, child in children.items():
        result = check_config(child, "analysis", check_paths=check_paths)
        errors.extend(f"{charge}: {error}" for error in result["errors"])
        warnings.extend(f"{charge}: {warning}" for warning in result["warnings"])
        directories = {}
        for key in CHARGE_PATH_KEYS:
            directory = combined_path(child, child["common"]["path"][key], snapshot=key == "snapshot_dir")
            directories[key] = str(directory)
            if check_paths and not directory.is_dir():
                errors.append(f"{charge}: charge_inputs.{charge}.{key} is not a directory: {directory}")
        species[charge] = directories
    return {"errors": errors, "warnings": warnings, "modes": modes(config),
            "period_strategy": "combined" if config["execution"].get("combine_period") else "single",
            "validation_level": "routing-and-file-presence" if check_paths else "routing-only",
            "charge_inputs": species}
