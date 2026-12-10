"""JSON/YAML composition, authoring layers and definition-relative paths.

Objects merge recursively; arrays and scalars replace. Paths are relative to the
file defining their value, never the caller's working directory. ``wp_files``
contains basenames relative to wp_dir, not configuration-relative input paths.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
from dataclasses import dataclass, field
from pathlib import Path
import re
import sys
from typing import Any, Mapping

from .config_formats import ConfigError, load_document
from .config_layers import compile_layers, merge as _merge, origins_for as _origins


ROOT_NAMES = ("H3L_TOOLKIT_ROOT", "H3L_DATA_ROOT", "H3L_WORK_ROOT", "H3L_RESOURCE_ROOT")
_VARIABLE = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}|\$([A-Za-z_][A-Za-z0-9_]*)")
_PATH_KEYS = {
    "file", "files", "mc_file_for_absorption", "trained_data_dir", "score_eff_dir",
    "out_dir", "QA_dir", "WP_dir", "analysisresults_paths", "mc_paths",
}


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def fingerprint(value: Any) -> str:
    return hashlib.sha256(canonical_bytes(value)).hexdigest()


def expand(value: str, environment: Mapping[str, str], label: str) -> str:
    literal = "\x00H3L_DOLLAR\x00"
    value = value.replace("$$", literal)

    def substitute(match: re.Match[str]) -> str:
        name = match.group(1) or match.group(2)
        if name not in environment or not environment[name]:
            raise ConfigError(f"{label}: unset environment variable {name}")
        return environment[name]

    result = _VARIABLE.sub(substitute, value)
    if "${" in result:
        raise ConfigError(f"{label}: unsupported environment placeholder (use ${{NAME}})")
    return result.replace(literal, "$")


def is_path_key(key: str) -> bool:
    return key in _PATH_KEYS or key.endswith(("_path", "_paths", "_dir", "_file", "_files"))


@dataclass
class ResolvedConfig:
    data: dict
    source: Path
    sources: list[dict]
    roots: dict[str, str]
    profile: str | None
    origins: dict[tuple, Path]
    layers: list[dict] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def sha256(self) -> str:
        return fingerprint(self.data)


def toolkit_root(override: str | Path | None = None) -> Path:
    value = override or os.environ.get("H3L_TOOLKIT_ROOT")
    if value:
        return Path(value).expanduser().resolve()
    module = Path(__file__).resolve()
    source = module.parents[3]
    if (module.parent.parent.name == "python" and module.parent.parent.parent.name == "src"
            and (source / "entrypoints" / "H3LRunStage.C").is_file()):
        return source
    # Normal wheel installs use sys.prefix/share. --target installs place share
    # alongside the package, so also inspect that prefix and its ancestors.
    candidates = [Path(sys.prefix) / "share/h3l-toolkit"]
    candidates.extend(parent / "share/h3l-toolkit" for parent in module.parents)
    for candidate in candidates:
        if (candidate / "entrypoints/H3LRunStage.C").is_file():
            return candidate.resolve()
    raise ConfigError("toolkit runtime assets not found; set H3L_TOOLKIT_ROOT to a complete checkout or install the wheel data files")


def resolve_config(path: str | Path, *, profile: str | None = None,
                   root: str | Path | None = None,
                   environment: Mapping[str, str] | None = None) -> ResolvedConfig:
    env = dict(os.environ if environment is None else environment)
    root_path = toolkit_root(root or env.get("H3L_TOOLKIT_ROOT"))
    env["H3L_TOOLKIT_ROOT"] = str(root_path)
    sources: list[dict] = []
    explicit: list[tuple[dict, dict]] = []

    def read(source: Path, stack: tuple[Path, ...] = ()) -> tuple[dict, dict]:
        source = source.expanduser().resolve()
        if source in stack:
            raise ConfigError("config include cycle: " + " -> ".join(map(str, (*stack, source))))
        try:
            raw_bytes = source.read_bytes()
            raw = load_document(source, raw_bytes)
        except (OSError, ValueError) as exc:
            raise ConfigError(f"cannot load config {source}: {exc}") from exc
        removals = raw.pop('remove', [])
        if not stack:
            explicit.append((copy.deepcopy(raw), _origins(raw, source)))
        sources.append({"path": str(source), "sha256": hashlib.sha256(raw_bytes).hexdigest()})
        result: dict = {}
        origins: dict = {}
        for directive in ("extends", "include"):
            includes = raw.pop(directive, [])
            if isinstance(includes, str):
                includes = [includes]
            if not isinstance(includes, list) or not all(isinstance(x, str) for x in includes):
                raise ConfigError(f"{source}: {directive} must be a path or array of paths")
            for item in includes:
                included = Path(expand(item, env, str(source)))
                if not included.is_absolute():
                    included = source.parent / included
                data, incoming = read(included, (*stack, source))
                _merge(result, data, origins, incoming)
        if not isinstance(removals, list) or any(not isinstance(p, str) or not p.startswith('/') for p in removals):
            raise ConfigError('remove must be a list of JSON Pointer paths')
        if removals:
            if raw.get('config_version', result.get('config_version')) != 2:
                raise ConfigError('remove requires config_version: 2')
            for pointer in removals:
                keys = tuple(p.replace('~1', '/').replace('~0', '~') for p in pointer[1:].split('/'))
                node = result
                for key in keys[:-1]:
                    if not isinstance(node, dict) or key not in node:
                        raise ConfigError(f'{source}: cannot remove absent key {pointer}')
                    node = node[key]
                if not isinstance(node, dict) or keys[-1] not in node:
                    raise ConfigError(f'{source}: cannot remove absent key {pointer}; arrays must be replaced whole')
                del node[keys[-1]]
                for old in list(origins):
                    if old[:len(keys)] == keys:
                        del origins[old]
        _merge(result, raw, origins, _origins(raw, source))
        return result, origins

    source = Path(path).expanduser().resolve()
    data, origins = read(source)
    profiles = data.pop("profiles", {})
    if not isinstance(profiles, dict):
        raise ConfigError("profiles must be an object")
    if profile:
        overlay = profiles.get(profile)
        if not isinstance(overlay, dict):
            raise ConfigError(f"unknown profile {profile!r}; available: {', '.join(profiles)}")
        incoming = {p[2:]: s for p, s in origins.items() if p[:2] == ("profiles", profile)}
        if "extends" in overlay or "include" in overlay:
            raise ConfigError("profile overlays cannot include files; put includes at the config root")
        _merge(data, overlay, origins, incoming)
        explicit.append((copy.deepcopy(overlay), incoming))

    data, origins, layers, warnings = compile_layers(data, origins, source, explicit)

    runtime = data.pop("runtime", {})
    if not isinstance(runtime, dict) or not isinstance(runtime.get("roots", {}), dict):
        raise ConfigError("runtime and runtime.roots must be objects")
    supplied = runtime.get("roots", {})
    defaults = {"H3L_TOOLKIT_ROOT": str(root_path), "H3L_WORK_ROOT": str(root_path / "runs"),
                "H3L_RESOURCE_ROOT": str(root_path / "resources")}
    roots = dict(defaults)
    for name in ROOT_NAMES:
        short = name.removeprefix("H3L_").lower()
        raw = env.get(name) or supplied.get(name, supplied.get(short, defaults.get(name)))
        if raw is None:
            continue
        if not isinstance(raw, str) or not raw:
            raise ConfigError(f"runtime.roots.{name} must be a non-empty path")
        # Environment and CLI roots are caller-relative; config roots are file-relative.
        expanded = Path(expand(raw, {**env, **roots}, name)).expanduser()
        if not expanded.is_absolute() and name not in env:
            defining = origins.get(("runtime", "roots", name),
                                  origins.get(("runtime", "roots", short), source))
            expanded = defining.parent / expanded
        roots[name] = str(expanded.resolve())
    env.update(roots)

    def walk(value: Any, pointer: tuple = (), path_context: bool = False) -> Any:
        if isinstance(value, dict):
            return {k: walk(v, pointer + (k,), is_path_key(k) and "wp_files" not in pointer)
                    for k, v in value.items()}
        if isinstance(value, list):
            return [walk(v, pointer + (i,), path_context) for i, v in enumerate(value)]
        if not isinstance(value, str):
            return value
        expanded = expand(value, env, ".".join(map(str, pointer)))
        if not path_context or not expanded or "://" in expanded:
            return expanded
        target = Path(expanded).expanduser()
        if not target.is_absolute():
            target = origins.get(pointer, source).parent / target
        return str(target.resolve())

    resolved = walk(data)
    paths = resolved.setdefault("common", {}).setdefault("path", {})
    defaults_for_output = {"output_dir": "Outputs", "snapshot_dir": "SnapShotsData/default",
                           "model_dir": "Outputs/MLProcess/default/TrainedModels",
                           "wp_dir": "Outputs/MLProcess/default/WorkingPoint",
                           "qa_dir": "Outputs/MLProcess/default/QAPlots"}
    for key, subpath in defaults_for_output.items():
        paths.setdefault(key, str(Path(roots["H3L_WORK_ROOT"]) / subpath))
    return ResolvedConfig(resolved, source, sources, roots, profile, origins, layers, warnings)


def combined_path(config: dict, raw: str, *, snapshot: bool = False) -> Path:
    """Mirror existing combined-period directory routing, without changing tags."""
    path = Path(raw)
    execution = config.get("execution", {})
    if not execution.get("combine_period") or execution.get("flat_combined_output"):
        return path
    periods = config.get("common", {}).get("periods", [])
    tags = [re.sub(r"[^A-Za-z0-9_-]", "_", str(p.get("tag", f"period_{i}")))
            for i, p in enumerate(periods)]
    tag = "_".join(x for x in tags if x) or "combined_period"
    return path.parent / tag if snapshot else path.parent.parent / tag / path.name
