"""Subprocess orchestration; no analysis formulas or ROOT object mutations."""

from __future__ import annotations

from contextlib import ExitStack
import copy
from datetime import datetime, timezone
import hashlib
import json
import os
import re
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time
import uuid

from .config import ConfigError, ResolvedConfig, combined_path, fingerprint
from .config_layers import leaf_values
from .contracts import record_cache
from .preflight import check_config, modes, stages
from .ratio_inputs import is_charge_ratio
from .provenance import (atomic_json, cache_fingerprint, check_cache, environment_metadata,
                         file_stat, git_metadata, input_stats, lock, source_fingerprint, stage_cache_fingerprints)


def executable(name: str, variable: str, *, required: bool) -> str:
    value = os.environ.get(variable) or (sys.executable if name == "python3" else name)
    selected = shutil.which(value)
    if selected:
        # Do not resolve symlinks: a Python venv's symlink is meaningful.
        return str(Path(selected).absolute())
    if required:
        raise ConfigError(f"{variable} executable not found: {value}; activate the environment or set {variable}")
    return value


def cpp_string(value: str) -> str:
    return json.dumps(value, ensure_ascii=True)


def command_for(root: Path, config: Path, stage: str, routed: dict,
                python: str, root_executable: str) -> list[str]:
    mode = routed[{"train": "training_mode", "wp": "wp_mode", "analysis": "analysis_mode"}[stage]]
    if stage in {"train", "wp"} and mode == "bdt_spectrum":
        mode = "cen_pt"
    if stage == "train":
        return [python, str(root / "entrypoints/train.py"), "--config-file", str(config), "--mix-mode", mode]
    macro = str(root / "entrypoints/H3LRunStage.C")
    expression = f"{macro}({cpp_string(str(config))},{cpp_string(stage)},{cpp_string(mode)})"
    return [root_executable, "-l", "-b", "-q", expression]


def isolated_config(config: dict, run: Path, stage: str) -> dict:
    result = copy.deepcopy(config)
    paths = result["common"]["path"]
    # For replay, only the output location changes. Labels, period tags, matter,
    # normalization, mode profiles, and flat_combined_output remain byte-equivalent.
    paths["output_dir"] = str(run / "Outputs")
    if stage in {"train", "all"}:
        relocated = {"snapshot_dir": "SnapShotsData/default", "model_dir": "Outputs/MLProcess/default/TrainedModels",
                     "wp_dir": "Outputs/MLProcess/default/WorkingPoint", "qa_dir": "Outputs/MLProcess/default/QAPlots"}
        for key, relative in relocated.items():
            paths[key] = str(run / relative)
        bdt = result.get("preprocess", {}).get("bdt", {})
        for key, common_key in (("snapshot_dir", "snapshot_dir"), ("model_dir", "model_dir"),
                                ("WP_dir", "wp_dir"), ("QA_dir", "qa_dir")):
            if key in bdt:
                bdt[key] = paths[common_key]
        wp = result.get("preprocess", {}).get("wp", {})
        for key, common_key in (("trained_data_dir", "snapshot_dir"), ("score_eff_dir", "wp_dir"), ("out_dir", "wp_dir")):
            if key in wp:
                wp[key] = paths[common_key]
    elif stage == "wp":
        raise ConfigError("isolated WP-only runs need an explicit config separating score_eff_dir from out_dir; use analysis replay or isolated all")
    return result


def write_targets(config: dict, stage: str) -> list[Path]:
    paths = config["common"]["path"]
    targets = []
    if stage in {"analysis", "all"}:
        targets.append(Path(paths["output_dir"]))
    if stage in {"train", "all"}:
        bdt = config.get("preprocess", {}).get("bdt", {})
        for key, override in (("snapshot_dir", "snapshot_dir"), ("model_dir", "model_dir"),
                              ("wp_dir", "WP_dir"), ("qa_dir", "QA_dir")):
            targets.append(combined_path(config, bdt.get(override, paths[key]), snapshot=key == "snapshot_dir"))
    if stage in {"wp", "all"}:
        wp = config.get("preprocess", {}).get("wp", {})
        targets.append(combined_path(config, wp.get("out_dir", paths["wp_dir"])))
    return sorted(set(p.resolve() for p in targets))


def ensure_write_scope(targets: list[Path], root: Path, work: Path, run: Path) -> None:
    protected = [root.parent / name for name in ("CodeSpace", "Outputs", "SnapShotsData")]
    for path in [run, *targets]:
        path = path.resolve()
        if any(path == p.resolve() or p.resolve() in path.parents for p in protected):
            raise ConfigError(f"read-only original location cannot be written: {path}; use --validation-replay or --isolate")
        if path != work and work not in path.parents and path != run and run not in path.parents:
            raise ConfigError(f"output outside H3L_WORK_ROOT: {path}; use --isolate (absolute legacy inputs remain unchanged)")


def analysis_output_target(config: dict) -> Path:
    """Mirror BuildRunConfig/RatioWorkflow output routing at the writer leaf.

    Ratio charge captures use TMemFile; only its ratio leaf is a disk writer.
    The whole output root remains the lock target so sibling runs serialize.
    """
    target = Path(config["common"]["path"]["output_dir"])
    execution = config.get("execution", {})
    if execution.get("combine_period"):
        if not execution.get("flat_combined_output"):
            periods = config.get("common", {}).get("periods", [])
            tags = [re.sub(r"[^A-Za-z0-9_-]", "_", str(p.get("tag", f"period_{i}")))
                    for i, p in enumerate(periods)]
            target /= "_".join(t for t in tags if t) or "combined_period"
    else:
        tags = config.get("common", {}).get("tags", {})
        target /= str(tags.get("period", "period")) + "_" + str(tags.get("period_mark", "mark"))
    mode = modes(config)["analysis_mode"]
    charge = ("matter_antimatter_ratio" if mode == "bdt_spectrum" and is_charge_ratio(config)
              else config.get("analysis", {}).get("selection", {}).get("is_matter", "both"))
    return target / mode / charge


def ensure_empty_analysis_output(config: dict, stage: str) -> None:
    if stage not in {"analysis", "all"}:
        return
    root = Path(config["common"]["path"]["output_dir"])
    target = analysis_output_target(config)
    # Retain conservative protection for old flat files at output_dir itself.
    if root.exists() and (not root.is_dir() or any(not p.is_dir() for p in root.iterdir())):
        raise ConfigError(f"refusing to overwrite nonempty analysis output target: {root}; use --isolate with a new run directory")
    if root.resolve() not in target.resolve().parents:
        raise ConfigError(f"analysis output target escapes output_dir: {target}")
    for parent in target.parents:
        if parent == root:
            break
        if parent.exists() and not parent.is_dir():
            raise ConfigError(f"analysis output parent is not a directory: {parent}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ConfigError(f"refusing to overwrite nonempty analysis output target: {target}; use --isolate with a new run directory")


def run_pipeline(resolved: ResolvedConfig, *, stage: str = "analysis", dry_run: bool = False,
                 run_dir: str | None = None, isolate: bool = False,
                 validation_replay: bool = False, cache_policy: str = "strict",
                 frozen_absorption_file: str | Path | None = None) -> int:
    analysis = resolved.data.get("analysis", {})
    corrections = analysis.get("corrections", {}) if isinstance(analysis, dict) else {}
    configured_frozen = corrections.get("frozen_absorption_file") if isinstance(corrections, dict) else None
    if configured_frozen and not (frozen_absorption_file and validation_replay):
        raise ConfigError("configured analysis.corrections.frozen_absorption_file requires explicit "
                          "--frozen-absorption-file and --validation-replay")
    if frozen_absorption_file and not validation_replay:
        raise ConfigError("--frozen-absorption-file requires --validation-replay")
    if validation_replay:
        if stage != "analysis":
            raise ConfigError("--validation-replay is analysis-only; it never trains or writes snapshots/WPs")
        isolate = True
    root = Path(resolved.roots["H3L_TOOLKIT_ROOT"])
    work = Path(resolved.roots["H3L_WORK_ROOT"])
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:10]
    run = Path(run_dir).expanduser().resolve() if run_dir else work / run_id
    config = isolated_config(resolved.data, run, stage) if isolate else copy.deepcopy(resolved.data)
    frozen_input = None
    if frozen_absorption_file:
        frozen_path = Path(frozen_absorption_file).expanduser().resolve()
        if not frozen_path.is_file():
            raise ConfigError(f"frozen absorption input does not exist: {frozen_path}")
        digest = hashlib.sha256()
        with frozen_path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        frozen_input = {"config_key": "analysis.corrections.frozen_absorption_file",
                        **file_stat(str(frozen_path)), "sha256": digest.hexdigest(),
                        "role": "explicit-validation-frozen-absorption"}
        config["execution"]["validation_replay"] = True
        corrections = config["analysis"].setdefault("corrections", {})
        if not isinstance(corrections, dict):
            raise ConfigError("analysis.corrections must be an object")
        corrections["frozen_absorption_file"] = str(frozen_path)
    result = check_config(config, stage, check_paths=not dry_run)
    if result["errors"]:
        raise ConfigError("preflight failed:\n  " + "\n  ".join(result["errors"]))
    targets = write_targets(config, stage)
    # Pure dry-runs may describe legacy locations, but may only write their run record.
    ensure_write_scope([] if dry_run else targets, root, work, run)
    if not dry_run:
        ensure_empty_analysis_output(config, stage)
    if not dry_run and stage in {"train", "all"}:
        cache_targets = write_targets(config, "train")
        for target in cache_targets:
            if target.exists() and any(target.iterdir()):
                raise ConfigError(f"refusing to overwrite existing cache/output directory: {target}; use a new isolated run")
    if not dry_run and stage == "wp":
        from .contracts import wp_filename
        wp_output = combined_path(config, config.get("preprocess", {}).get("wp", {}).get(
            "out_dir", config["common"]["path"]["wp_dir"]))
        table = wp_output / wp_filename(config, modes(config)["wp_mode"])
        if table.exists():
            raise ConfigError(f"refusing to overwrite existing working point: {table}")
    python = executable("python3", "PYTHON_EXECUTABLE", required=not dry_run)
    root_executable = executable("root", "ROOT_EXECUTABLE", required=not dry_run and stage != "train")
    routed = modes(config)
    if run.exists():
        raise ConfigError(f"run directory already exists (immutable runs cannot be reused): {run}")
    run.mkdir(parents=True)
    resolved_path = run / "resolved_config.json"
    atomic_json(resolved_path, config)
    resolved_path.chmod(0o444)
    resolved_bytes_sha = hashlib.sha256(resolved_path.read_bytes()).hexdigest()
    origins_path = run / "configuration_sources.json"
    atomic_json(origins_path, {"layers": resolved.layers, "warnings": resolved.warnings,
                              "origins": {'.'.join(map(str, p)): str(resolved.origins.get(p, resolved.source))
                                          for p, _ in leaf_values(resolved.data) if p}})
    origins_path.chmod(0o444)
    inputs = input_stats(config, stage)
    if frozen_input:
        inputs.append(frozen_input)
    code_sha = source_fingerprint(root)
    identity = cache_fingerprint(config, input_stats(config, "all"), code_sha)
    producer_ids = stage_cache_fingerprints(config, input_stats(config, "all"), code_sha)
    manifest = {"schema_version": 1, "run_id": run_id, "run_dir": str(run),
                "config": str(resolved_path), "source_config": str(resolved.source),
                "config_sources": resolved.sources, "profile": resolved.profile, "roots": resolved.roots,
                "config_sha256": fingerprint(config), "resolved_file_sha256": resolved_bytes_sha,
                "configuration_sources": {"path": str(origins_path),
                    "sha256": hashlib.sha256(origins_path.read_bytes()).hexdigest()},
                "source_sha256": code_sha, "git": git_metadata(root), "input_files": inputs,
                "environment": environment_metadata(python, root_executable, probe=not dry_run),
                "stage": stage, "dry_run": dry_run, "isolation": isolate,
                "validation_replay": validation_replay, "cache_policy": cache_policy,
                "absorption_replay_mode": "frozen-input" if frozen_input else
                    ("independent-recomputation" if validation_replay else "production"),
                "cache_contract": {"version": 2, "fingerprint": identity, "fingerprints": producer_ids,
                    "requirements": "matching producer fingerprint plus unchanged complete artifact inventory; legacy reuse explicitly marks unknown"},
                "preflight": result, "training_mode": routed["training_mode"], "wp_mode": routed["wp_mode"],
                "analysis_mode": routed["analysis_mode"], "status": "planned", "stages": [],
                "started_unix": time.time(), "validation_level": "changed"}
    for item in stages(stage):
        command = command_for(root, resolved_path, item, routed, python, root_executable)
        manifest["stages"].append({"stage": item, "status": "planned", "command": command,
                                   "log": str(run / "logs" / f"{item}.log"), "exit_code": None,
                                   "dry_run": dry_run})
    manifest_path = run / "manifest.json"
    atomic_json(manifest_path, manifest)
    print(f"Run: {run}", flush=True)
    print(f"Resolved config SHA256: {manifest['config_sha256']}", flush=True)
    for warning in result["warnings"]:
        print(f"WARNING: {warning}", flush=True)
    env = dict(os.environ)
    env.update(resolved.roots)
    env["PYTHON_EXECUTABLE"] = python
    env["ROOT_EXECUTABLE"] = root_executable
    env["ROOT_RDF_SNAPSHOT_INFO"] = env.get("ROOT_RDF_SNAPSHOT_INFO", "0")
    env["MPLCONFIGDIR"] = str(run / "cache" / "matplotlib")
    env["XDG_CACHE_HOME"] = str(run / "cache" / "xdg")
    if Path(root_executable).is_absolute():
        env["PATH"] = str(Path(root_executable).parent) + os.pathsep + env.get("PATH", "")
    try:
        with ExitStack() as stack:
            stack.enter_context(lock(run / ".run.lock"))
            if not dry_run:
                for target in targets:
                    key = hashlib.sha256(str(target).encode()).hexdigest()
                    stack.enter_context(lock(work / ".locks" / f"{key}.lock"))
                # Another run may have finished after the initial safety check.
                ensure_empty_analysis_output(config, stage)
            for record in manifest["stages"]:
                print(f"[{record['stage']}] {shlex.join(record['command'])}", flush=True)
                if dry_run:
                    record.update(status="dry-run", exit_code=None, cache_provenance="not-checked-dry-run")
                    atomic_json(run / f"run_manifest_{record['stage']}.json", {**manifest, **record})
                    continue
                if hashlib.sha256(resolved_path.read_bytes()).hexdigest() != resolved_bytes_sha:
                    raise ConfigError("immutable resolved config changed during run")
                record["cache_inputs"] = check_cache(config, record["stage"], producer_ids, cache_policy,
                                                     root=root, inputs=input_stats(config, "all"))
                record.update(status="running", started_unix=time.time())
                manifest["status"] = "running"
                atomic_json(manifest_path, manifest)
                log_path = Path(record["log"])
                log_path.parent.mkdir(parents=True, exist_ok=True)
                with log_path.open("w") as log_file:
                    process = subprocess.Popen(record["command"], cwd=root, env=env,
                                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                               errors="replace", bufsize=1)
                    try:
                        assert process.stdout is not None
                        for line in process.stdout:
                            log_file.write(line)
                            log_file.flush()
                            print(line, end="", flush=True)
                        code = process.wait()
                    except BaseException:
                        process.terminate()
                        try:
                            process.wait(timeout=10)
                        except subprocess.TimeoutExpired:
                            process.kill()
                            process.wait()
                        raise
                    finally:
                        if process.stdout is not None:
                            process.stdout.close()
                code = code if code >= 0 else 128 - code
                if code == 0:
                    record["produced_cache"] = record_cache(config, record["stage"], producer_ids[record["stage"]], manifest_path)
                record.update(status="executed" if code == 0 else "failed", exit_code=code, ended_unix=time.time())
                atomic_json(run / f"run_manifest_{record['stage']}.json", {**manifest, **record})
                atomic_json(manifest_path, manifest)
                if code:
                    manifest.update(status="failed", exit_code=code)
                    break
            else:
                manifest.update(status="dry-run" if dry_run else "executed", exit_code=None if dry_run else 0,
                                validation_level="routing-only" if dry_run else "executed-not-scientifically-validated")
    except BaseException as exc:
        manifest.update(status="interrupted" if isinstance(exc, KeyboardInterrupt) else "failed",
                        exit_code=130 if isinstance(exc, KeyboardInterrupt) else 1, error=str(exc))
        for record in manifest["stages"]:
            if record["status"] in {"planned", "running"}:
                record.update(status="not-run" if record["status"] == "planned" else "failed", error=str(exc))
        raise
    finally:
        manifest["ended_unix"] = time.time()
        atomic_json(manifest_path, manifest)
    return manifest.get("exit_code") or 0
