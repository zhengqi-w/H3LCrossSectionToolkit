"""File-presence cache contracts. These are not numerical physics validation."""

from __future__ import annotations

from pathlib import Path

from .config import ConfigError, combined_path
from .preflight import modes
from .provenance import atomic_json, file_stat


def _suffix(config: dict) -> str:
    analysis = config.get("analysis", {})
    selection = analysis.get("selection", {})
    if not selection.get("use_split_matter_antimatter", analysis.get("use_split_matter_antimatter", False)):
        return ""
    tag = str(selection.get("is_matter", "both")).lower().replace("-", "_")
    tag = {"m": "matter", "a": "antimatter", "anti": "antimatter", "anti_matter": "antimatter"}.get(tag, tag)
    return "_" + tag if tag in {"matter", "antimatter"} else ""


def bin_labels(config: dict, mode: str) -> list[str]:
    """Expected labels for complete standard-mode caches, matching existing names.

    Targeted jobs and preprocessing-specific overrides must be validated by a
    dedicated campaign; they are never automatically promoted to a full cache.
    """
    bins = config["common"].get("binning", {})
    labels = []
    if mode in {"bdt_spectrum", "topology_spectrum", "cen_pt"}:
        outer, rows, first, second = bins.get("cen_bins", []), bins.get("pt_bins_by_centrality", []), "cen", "pt"
    elif mode == "pt_ct":
        outer, rows, first, second = bins.get("pt_bins", []), bins.get("ct_bins_by_pt", []), "pt", "ct"
    elif mode == "rad_ct":
        outer, rows, first, second = bins.get("rad_bins", []), bins.get("ct_bins_by_rad", []), "rad", "ct"
    elif mode in {"ct_single", "pt_single"}:
        key, first = ("ct_bins_single", "ct") if mode == "ct_single" else ("pt_bins_single", "pt")
        edges = bins.get(key, [])
        return [f"{first}_{a:g}_{b:g}{_suffix(config)}" for a, b in zip(edges, edges[1:])]
    else:
        return []
    for (a, b), edges in zip(zip(outer, outer[1:]), rows):
        labels.extend(f"{first}_{a:g}_{b:g}_{second}_{c:g}_{d:g}{_suffix(config)}"
                      for c, d in zip(edges, edges[1:]))
    return labels


def wp_filename(config: dict, mode: str) -> str:
    profile = "bdt_spectrum" if mode == "cen_pt" else mode
    configured = config["common"].get("wp_files", {}).get(profile)
    if configured:
        name = str(configured)
        if not name.startswith("WorkingPoint_"):
            name = "WorkingPoint_" + name
        if not name.endswith(".txt"):
            name += ".txt"
    else:
        preprocess = "cen_pt" if mode == "bdt_spectrum" else mode
        name = "WorkingPoint_mode_" + preprocess + ".txt"
    return name[:-4] + _suffix(config) + ".txt"


def record_cache(config: dict, stage: str, identity: str, manifest_path: Path) -> dict:
    if stage == "analysis":
        return {"status": "not-a-cache-producer", "validation_level": "executed"}
    block = config.get("preprocess", {}).get("bdt" if stage == "train" else "wp", {})
    unsupported = [k for k, v in block.items() if v and
                   (k.startswith("target_") or k in {"pt_bin", "ct_bin", "periods", "use_split_matter_antimatter",
                    "snapshot_dir", "trained_data_dir", "model_dir", "WP_dir", "score_eff_dir", "out_dir",
                    "cen_bins", "pt_bins", "ct_bins", "ct_bins_by_rad", "pt_bins_by_centrality", "ct_bins_single"})]
    if unsupported:
        return {"status": "not-attested", "reason": "targeted/overridden preprocessing requires dedicated validation",
                "keys": unsupported, "validation_level": "executed"}
    routed = modes(config)
    labels = bin_labels(config, routed["training_mode" if stage == "train" else "wp_mode"])
    if not labels:
        return {"status": "not-attested", "reason": "no supported complete bin contract", "validation_level": "executed"}
    paths = config["common"]["path"]
    snapshots = combined_path(config, paths["snapshot_dir"], snapshot=True)
    models = combined_path(config, paths["model_dir"])
    wp = combined_path(config, paths["wp_dir"])
    expected: list[Path] = []
    if stage == "train":
        closure = bool(config.get("execution", {}).get("mc_closure_test"))
        directories = (snapshots,) if closure else (snapshots, models, wp)
        for label in labels:
            expected.extend((snapshots / f"data_{label}.root", snapshots / f"mc_{label}.root"))
            if not closure:
                expected.extend((models / f"Model_BDT_{label}.pkl", models / f"Model_BDT_{label}.json",
                                 wp / f"score_efficiency_array_{label}.txt"))
    else:
        directories = (wp,)
        table = wp / wp_filename(config, routed["wp_mode"])
        expected = [table]
        if table.exists():
            rows = [line for line in table.read_text().splitlines() if line.strip() and not line.lstrip().startswith("#")]
            if len(rows) != len(labels):
                raise ConfigError(f"WP table bin coverage is incomplete: {table} ({len(rows)} rows, expected {len(labels)})")
    inventory = [file_stat(str(path)) for path in expected]
    missing = [x["path"] for x in inventory if x.get("status") != "present" or not x.get("size")]
    if missing:
        raise ConfigError("stage exited successfully but expected cache artifacts are missing/empty:\n  " + "\n  ".join(missing))
    record = {"contract_version": 2, "producer": stage, "fingerprint": identity,
              "run_manifest": str(manifest_path), "artifacts": inventory, "expected_bin_labels": labels,
              "validation_level": "structurally-complete-file-presence-only",
              "scientifically_validated": False}
    for directory in directories:
        atomic_json(directory / f".h3l-cache-{stage}.json", record)
    return {"status": "fingerprinted", "markers": [str(d / f".h3l-cache-{stage}.json") for d in directories],
            "artifact_count": len(inventory), "validation_level": record["validation_level"]}
