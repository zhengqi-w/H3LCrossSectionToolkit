"""Explicit charge-specific inputs for analysis-only matter/antimatter ratios."""

from __future__ import annotations

import copy
from pathlib import Path

from .config import ConfigError


CHARGES = ("matter", "antimatter")
CHARGE_PATH_KEYS = ("snapshot_dir", "model_dir", "wp_dir", "qa_dir")
RATIO_SWITCH = "process_matter_antimatter_ratio"


def is_charge_ratio(config: dict) -> bool:
    """Use the same explicit-block precedence as the C++ BDT dispatcher."""
    analysis = config.get("analysis", {})
    if not isinstance(analysis, dict):
        return False
    block = analysis.get("bdt_spectrum", {})
    if isinstance(block, dict) and RATIO_SWITCH in block:
        return block[RATIO_SWITCH] is True
    profiles = analysis.get("mode_profiles", {})
    profile = profiles.get("bdt_spectrum", {}) if isinstance(profiles, dict) else {}
    if not isinstance(block, dict) or not isinstance(profile, dict):
        return False
    return block.get(RATIO_SWITCH, profile.get(RATIO_SWITCH, False)) is True


def charge_configs(config: dict, *, stage: str = "analysis") -> dict[str, dict]:
    """Build independent configs; mapped common paths retain normal routing.

    The outer output path and all selections, binning, fits, and corrections
    remain unchanged. Each child disables ratio dispatch so it can use the
    ordinary producer fingerprints and strict cache checks for that species.
    No flat/both cache is inferred when an explicit mapping is absent.
    """
    if not is_charge_ratio(config):
        return {}
    if stage != "analysis":
        raise ConfigError("charge ratio inputs are analysis-only; run matter/antimatter train and wp stages separately")
    mode = str(config.get("execution", {}).get("analysis_mode", "")).lower().replace("-", "_")
    if mode != "bdt_spectrum":
        raise ConfigError("charge ratio inputs require execution.analysis_mode=bdt_spectrum")
    analysis = config["analysis"]
    profiles = analysis.get("mode_profiles", {})
    if not isinstance(profiles, dict) or not isinstance(profiles.get("bdt_spectrum", {}), dict):
        raise ConfigError("charge ratio inputs require analysis.mode_profiles.bdt_spectrum to be an object")
    selection = analysis.get("selection", {})
    if not isinstance(selection, dict) or selection.get("is_matter") != "both":
        raise ConfigError("charge ratio inputs require analysis.selection.is_matter=both")
    if selection.get("use_split_matter_antimatter") is not True:
        raise ConfigError("charge ratio inputs require analysis.selection.use_split_matter_antimatter=true")
    mapping = analysis.get("bdt_spectrum", {}).get("charge_inputs")
    if not isinstance(mapping, dict) or set(mapping) != set(CHARGES):
        raise ConfigError("charge ratio requires analysis.bdt_spectrum.charge_inputs with explicit matter and antimatter paths; both caches cannot substitute")
    common = config.get("common", {})
    if not isinstance(common, dict) or not isinstance(common.get("path"), dict):
        raise ConfigError("charge ratio inputs require common.path to be an object")
    result = {}
    for charge in CHARGES:
        paths = mapping[charge]
        if not isinstance(paths, dict) or set(paths) != set(CHARGE_PATH_KEYS):
            raise ConfigError(f"charge_inputs.{charge} must contain exactly snapshot_dir, model_dir, wp_dir, qa_dir")
        for key in CHARGE_PATH_KEYS:
            value = paths[key]
            if not isinstance(value, str) or not value or "\0" in value or not Path(value).is_absolute():
                raise ConfigError(f"charge_inputs.{charge}.{key} must be a nonempty absolute path")
        child = copy.deepcopy(config)
        child["analysis"]["selection"]["is_matter"] = charge
        child["analysis"].setdefault("bdt_spectrum", {})[RATIO_SWITCH] = False
        child["analysis"]["bdt_spectrum"].pop("charge_inputs", None)
        child["analysis"].setdefault("mode_profiles", {}).setdefault("bdt_spectrum", {})[RATIO_SWITCH] = False
        child["common"]["path"].update(paths)
        result[charge] = child
    return result
