"""Command-line interface, kept ROOT-free until execution is requested."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from . import __version__
from .config import ConfigError, resolve_config, toolkit_root
from .config_layers import leaf_values
from .preflight import check_config
from .provenance import (atomic_json, cache_fingerprint, check_cache, environment_metadata,
                         input_stats, probe_pyroot, source_fingerprint, stage_cache_fingerprints)
from .runner import executable, run_pipeline


def parser() -> argparse.ArgumentParser:
    cli = argparse.ArgumentParser(prog="h3l", description="Portable H3L analysis workflow launcher")
    cli.add_argument("--version", action="version", version=__version__)
    commands = cli.add_subparsers(dest="command", required=True)
    for name in ("resolve", "explain", "preflight", "run", "cache-check"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
        command.add_argument("--profile", help="named overlay in the configuration's profiles object")
        command.add_argument("--toolkit-root", type=Path, help="source/resource installation root")
        if name not in {"resolve", "explain"}:
            command.add_argument("--stage", choices=("train", "wp", "analysis", "all"), default="analysis")
        if name in {"preflight", "cache-check"}:
            command.add_argument("--check-paths", action="store_true")
        if name in {"run", "cache-check"}:
            command.add_argument("--cache-policy", choices=("strict", "legacy"), default="strict",
                                 help="legacy explicitly permits missing provenance, never a known mismatch")
        if name == "run":
            command.add_argument("--dry-run", action="store_true", help="plan without ROOT, imports, or data writes")
            command.add_argument("--run-dir", help="new run record directory; existing runs are immutable")
            command.add_argument("--isolate", action="store_true", help="relocate stage outputs into the new run")
            command.add_argument("--validation-replay", action="store_true",
                                 help="analysis-only replay; isolate output_dir, preserve all upstream paths and plot labels")
            command.add_argument("--frozen-absorption-file", type=Path,
                                 help="explicit validation-only frozen correction input; requires --validation-replay")
        if name == "resolve":
            command.add_argument("--output", type=Path, help="write resolved JSON; never overwrites an existing file")
            command.add_argument("--metadata", action="store_true", help="include sources, roots and SHA256 in stdout")
        if name == "explain":
            command.add_argument("--key", help="dot-separated resolved parameter, e.g. preprocess.bdt.hyperparams.max_depth")
    doctor = commands.add_parser("doctor")
    doctor.add_argument("--toolkit-root", type=Path)
    doctor.add_argument("--probe", action="store_true", help="execute version probes, including ROOT")
    return cli


def doctor(root: Path, probe: bool) -> int:
    problems = []
    report = {"toolkit_root": str(root), "launcher_python": sys.executable,
              "python_version": sys.version, "roots": {k: v for k, v in os.environ.items() if k.startswith("H3L_")}}
    for variable, name in (("PYTHON_EXECUTABLE", "python3"), ("ROOT_EXECUTABLE", "root")):
        try:
            selected = executable(name, variable, required=True)
            report[variable] = selected
            if probe:
                result = subprocess.run([selected, "--version"], capture_output=True, text=True, timeout=30, check=False)
                report[f"{variable}_version"] = (result.stdout + result.stderr).strip()
                if result.returncode:
                    problems.append(f"{variable} version probe failed ({result.returncode})")
        except (ConfigError, subprocess.TimeoutExpired) as exc:
            problems.append(str(exc))
    for item in ("entrypoints/train.py", "entrypoints/H3LRunStage.C", "entrypoints/ProcessAnalysis.C"):
        if not (root / item).is_file():
            problems.append(f"missing toolkit file: {root / item}")
    if probe and not problems:
        report["environment"] = environment_metadata(report["PYTHON_EXECUTABLE"], report["ROOT_EXECUTABLE"], probe=True)
        if "error" in report["environment"]["versions"]:
            problems.append("Python package version probe failed")
        report["pyroot"] = probe_pyroot(report["PYTHON_EXECUTABLE"], report["ROOT_EXECUTABLE"],
                                        report["ROOT_EXECUTABLE_version"])
        problems.extend(report["pyroot"]["errors"])
    report["errors"] = problems
    report["note"] = "Pure dry-run and config preflight do not require ROOT. File presence is not physics validation."
    print(json.dumps(report, indent=2))
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        if args.command == "doctor":
            return doctor(toolkit_root(args.toolkit_root), args.probe)
        resolved = resolve_config(args.config, profile=args.profile, root=args.toolkit_root)
        origins = {'.'.join(map(str, pointer)): str(resolved.origins.get(pointer, resolved.source))
                   for pointer, _ in leaf_values(resolved.data) if pointer}
        if args.command == "explain":
            if args.key:
                value = resolved.data
                pointer = []
                try:
                    for part in args.key.split('.'):
                        key = int(part) if isinstance(value, list) else part
                        pointer.append(key)
                        value = value[key]
                except (KeyError, ValueError, IndexError, TypeError) as exc:
                    raise ConfigError(f"unknown resolved parameter {args.key}") from exc
                source = resolved.origins.get(tuple(pointer), resolved.source)
                layers = []
                for layer in resolved.layers:
                    relevant = [field for field in layer.get('fields', [])
                                if field == args.key or field.startswith(args.key + '.')
                                or args.key.startswith(field + '.')]
                    if relevant:
                        layers.append({**layer, 'fields': relevant})
                report = {"key": args.key, "value": value, "source": str(source),
                          "layers": layers}
            else:
                report = {"origins": origins, "layers": resolved.layers, "warnings": resolved.warnings}
            print(json.dumps(report, indent=2, allow_nan=False))
            return 0
        if args.command == "resolve":
            if args.output:
                if args.output.exists():
                    raise ConfigError(f"refusing to overwrite existing resolved config: {args.output}")
                atomic_json(args.output, resolved.data)
                args.output.chmod(0o444)
            value = ({"config": resolved.data, "sha256": resolved.sha256,
                      "sources": resolved.sources, "roots": resolved.roots,
                      "layers": resolved.layers, "origins": origins,
                      "warnings": resolved.warnings} if args.metadata else resolved.data)
            print(json.dumps(value, indent=2, allow_nan=False))
            return 0
        if args.command == "run":
            return run_pipeline(resolved, stage=args.stage, dry_run=args.dry_run, run_dir=args.run_dir,
                                isolate=args.isolate, validation_replay=args.validation_replay,
                                cache_policy=args.cache_policy, frozen_absorption_file=args.frozen_absorption_file)
        result = check_config(resolved.data, args.stage, check_paths=args.check_paths)
        if args.command == "cache-check" and not result["errors"]:
            identity = cache_fingerprint(resolved.data, input_stats(resolved.data, "all"),
                                         source_fingerprint(Path(resolved.roots["H3L_TOOLKIT_ROOT"])))
            result["cache_fingerprint"] = identity
            producer_ids = stage_cache_fingerprints(resolved.data, input_stats(resolved.data, "all"),
                                                    source_fingerprint(Path(resolved.roots["H3L_TOOLKIT_ROOT"])))
            result["cache_fingerprints"] = producer_ids
            result["cache_inputs"] = check_cache(resolved.data, args.stage, producer_ids, args.cache_policy,
                                                root=Path(resolved.roots["H3L_TOOLKIT_ROOT"]),
                                                inputs=input_stats(resolved.data, "all"))
        print(json.dumps({"config": str(resolved.source), "config_sha256": resolved.sha256,
                          "stage": args.stage, **result}, indent=2))
        return 1 if result["errors"] else 0
    except (ConfigError, OSError, ValueError) as exc:
        print(f"h3l: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("h3l: interrupted", file=sys.stderr)
        return 130


def legacy_main(argv: list[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    commands = {"resolve", "explain", "preflight", "run", "doctor", "cache-check"}
    if not arguments or arguments[0].startswith("-") or arguments[0] in commands:
        return main(arguments or ["--help"])
    config = arguments.pop(0)
    if not Path(config).is_file():
        candidates = (toolkit_root() / config, toolkit_root() / "entrypoints" / config)
        config = str(next((p for p in candidates if p.is_file()), Path(config)))
    stage = "analysis"
    dry_run = False
    if arguments and arguments[0].lower() in {"true", "false"}:
        dry_run = arguments.pop(0).lower() == "true"
        stage = "all" if dry_run else "analysis"
    elif arguments and not arguments[0].startswith("-"):
        stage = arguments.pop(0)
        if arguments and arguments[0].lower() in {"true", "false"}:
            dry_run = arguments.pop(0).lower() == "true"
    translated = ["run", config, "--stage", stage, *(["--dry-run"] if dry_run else []), *arguments]
    return main(translated)
