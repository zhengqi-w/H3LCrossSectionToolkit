"""Atomic run records and conservative, explicit cache provenance checks."""

from __future__ import annotations

from contextlib import contextmanager
import ast
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tarfile
import tempfile
import time
from typing import Any, Iterator

from .config import ConfigError, combined_path, fingerprint
from .preflight import active_input_paths, modes
from .ratio_inputs import charge_configs, is_charge_ratio


def atomic_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(json.dumps(value, indent=2, sort_keys=True, allow_nan=False).encode() + b"\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


@contextmanager
def lock(path: Path) -> Iterator[None]:
    """Kernel-backed nonblocking lock; a dead process cannot leave a stale lock."""
    import fcntl

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+") as stream:
        try:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ConfigError(f"run/output is locked: {path}") from exc
        stream.seek(0)
        stream.truncate()
        stream.write(json.dumps({"pid": os.getpid(), "started_unix": time.time()}))
        stream.flush()
        try:
            yield
        finally:
            fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def file_stat(raw: str) -> dict:
    path = Path(raw)
    record: dict = {"path": raw}
    if "://" in raw:
        return {**record, "status": "remote-uninspected"}
    try:
        info = path.stat()
        record.update(status="present", size=info.st_size, mtime_ns=info.st_mtime_ns,
                      device=info.st_dev, inode=info.st_ino)
    except OSError as exc:
        record.update(status="unavailable", error=str(exc))
    return record


def probe_pyroot(python: str, root_executable: str, root_version: str) -> dict:
    code = """import json, sys, ROOT
print(json.dumps({"module_path": ROOT.__file__, "version": ROOT.gROOT.GetVersion(),
                  "python_prefix": sys.prefix,
                  "libcore_path": str(ROOT.gSystem.DynamicPathName("libCore", True))}))
"""
    record: dict = {"errors": []}
    try:
        result = subprocess.run([python, "-c", code], capture_output=True, text=True, timeout=60, check=False)
        if result.returncode:
            return {"errors": ["PyROOT import failed: " + result.stderr.strip()], "python_executable": python}
        # ROOT may print startup diagnostics before the structured result.
        lines = [line for line in result.stdout.splitlines() if line.startswith("{")]
        record.update(json.loads(lines[-1]))
        selected_prefix = Path(root_executable).absolute().parent.parent
        paths = [Path(record[key]).resolve() for key in ("module_path", "libcore_path") if record.get(key)]
        record["root_executable_prefix"] = str(selected_prefix)
        if not any(selected_prefix.resolve() == p or selected_prefix.resolve() in p.parents for p in paths):
            record["errors"].append("PyROOT module/libCore does not belong to the selected ROOT executable prefix")
        version = re.search(r"(?:Version:?\s*)(\d+)[./](\d+)[./](\d+)", root_version, re.IGNORECASE)
        imported = re.search(r"(\d+)[./](\d+)[./](\d+)", record["version"])
        if not version or not imported:
            record["errors"].append("could not compare ROOT executable and PyROOT versions")
        elif tuple(map(int, version.groups())) != tuple(map(int, imported.groups())):
            record["errors"].append("ROOT executable and PyROOT versions differ")
    except (OSError, ValueError, IndexError, subprocess.TimeoutExpired) as exc:
        record["errors"].append(str(exc))
    return record


def input_stats(config: dict, stage: str) -> list[dict]:
    return [{"config_key": label, **file_stat(raw)} for label, raw in active_input_paths(config, stage)
            if isinstance(raw, str) and raw]


def git_metadata(root: Path) -> dict:
    def git(*arguments: str) -> str:
        result = subprocess.run(["git", "-C", str(root), *arguments], capture_output=True, text=True,
                                timeout=15, check=False)
        return result.stdout.strip() if result.returncode == 0 else ""
    try:
        status = git("status", "--porcelain=v1", "--untracked-files=normal")
        return {"root": git("rev-parse", "--show-toplevel"), "commit": git("rev-parse", "HEAD") or None,
                "dirty": bool(status), "status": status.splitlines()}
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {"status": "unavailable", "error": str(exc)}


def source_fingerprint(root: Path) -> str:
    digest = hashlib.sha256()
    for directory in ("src", "include", "entrypoints", "third_party/alipwg"):
        for path in sorted((root / directory).rglob("*")):
            if path.is_file() and path.suffix in {".py", ".C", ".h", ".hpp", ".cxx", ".cpp"}:
                digest.update(str(path.relative_to(root)).encode())
                digest.update(path.read_bytes())
    return digest.hexdigest()


def environment_metadata(python: str, root_executable: str, *, probe: bool) -> dict:
    record = {"launcher_python": sys.version, "python_executable": python,
              "root_executable": root_executable, "platform": platform.platform(),
              "selected_environment": {k: os.environ[k] for k in
                  ("CONDA_DEFAULT_ENV", "CONDA_PREFIX", "ROOTSYS", "PYTHON_EXECUTABLE", "ROOT_EXECUTABLE")
                  if k in os.environ}, "versions": {"status": "not-probed-pure-dry-run"}}
    if probe:
        code = """import sys, json, importlib.metadata as metadata
out = {"python": sys.version}
for name in ["numpy", "scipy", "pandas", "scikit-learn", "xgboost", "hipe4ml", "matplotlib", "uproot", "awkward", "optuna"]:
    try:
        out[name] = metadata.version(name)
    except metadata.PackageNotFoundError:
        out[name] = None
print(json.dumps(out))
"""
        try:
            result = subprocess.run([python, "-c", code], capture_output=True, text=True, timeout=30, check=False)
            record["versions"] = json.loads(result.stdout) if result.returncode == 0 else {"error": result.stderr}
        except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
            record["versions"] = {"error": str(exc)}
        try:
            result = subprocess.run([root_executable, "--version"], capture_output=True, text=True,
                                    timeout=30, check=False)
            record["root_version"] = (result.stdout + result.stderr).strip()
        except (OSError, subprocess.TimeoutExpired) as exc:
            record["root_version"] = {"error": str(exc)}
    return record


def cache_fingerprint(config: dict, inputs: list[dict], code_sha: str) -> str:
    # Output relocation must not change the physics/cache identity. Everything
    # else is retained, deliberately rejecting uncertain compatibility.
    ignored = {"output_dir", "snapshot_dir", "model_dir", "qa_dir", "wp_dir", "QA_dir", "WP_dir",
               "trained_data_dir", "score_eff_dir", "out_dir"}

    def strip(value: Any) -> Any:
        if isinstance(value, dict):
            return {k: strip(v) for k, v in value.items() if k not in ignored}
        if isinstance(value, list):
            return [strip(v) for v in value]
        return value
    return fingerprint({"contract_version": 1, "config": strip(config),
                        "inputs": inputs, "physics_source_sha256": code_sha})


def stage_cache_fingerprints(config: dict, inputs: list[dict], code_sha: str) -> dict[str, str]:
    """Producer-specific configuration dependencies; source changes stay conservative."""
    common = config.get("common", {})
    execution = config.get("execution", {})
    analysis = config.get("analysis", {})
    selection = analysis.get("selection", {})
    routed = modes(config)
    train_mode = routed["training_mode"]
    profile_mode = "bdt_spectrum" if train_mode == "cen_pt" else train_mode
    profile = analysis.get("mode_profiles", {}).get(profile_mode, {})
    bin_keys = {"bdt_spectrum": ("cen_bins", "pt_bins_by_centrality"),
                "cen_pt": ("cen_bins", "pt_bins_by_centrality"),
                "topology_spectrum": ("cen_bins", "pt_bins_by_centrality"),
                "pt_ct": ("pt_bins", "ct_bins_by_pt"), "rad_ct": ("rad_bins", "ct_bins_by_rad"),
                "ct_single": ("ct_bins_single",), "pt_single": ("pt_bins_single",)}
    training_inputs = [x for x in inputs if x.get("config_key", "").endswith((".data_path", ".mc_path"))]
    training = {
        "execution": {k: execution.get(k) for k in
                      ("training_mode", "combine_period", "mc_closure_test", "mc_closure_use_generated_binning")},
        "periods": [{k: p.get(k) for k in ("tag", "data_path", "mc_path")}
                    for p in common.get("periods", [])] if execution.get("combine_period") else [],
        "period_tag": common.get("tags", {}).get("period"),
        "trees": {k: common.get("tree_names", {}).get(k) for k in ("data", "mc")},
        "selection": {k: common.get("selection", {}).get(k) for k in
                      ("basic_selection_data", "dynamic_its_cluster_selection")},
        "analysis_selection": {k: selection.get(k) for k in
                               ("is_matter", "use_split_matter_antimatter", "additional_data_selection_general")},
        "additional_data_selection": profile.get("additional_data_selection"),
        "binning": {k: common.get("binning", {}).get(k) for k in bin_keys.get(train_mode, ())},
        "preprocess": {k: v for k, v in config.get("preprocess", {}).get("bdt", {}).items()
                       if k != "skip_existing_training_outputs"},
    }
    train = cache_fingerprint(training, training_inputs, code_sha)
    wp = cache_fingerprint({
        "training_fingerprint": train, "mode": routed["wp_mode"],
        "binning": {k: common.get("binning", {}).get(k) for k in bin_keys.get(routed["wp_mode"], ())},
        "mode_profile": {k: v for k, v in analysis.get("mode_profiles", {}).get(
            "bdt_spectrum" if routed["wp_mode"] == "cen_pt" else routed["wp_mode"], {}).items()
            if k not in {"process_matter_antimatter_ratio", "ratio_ntrails"}},
        "preprocess": config.get("preprocess", {}).get("wp", {}),
        "parameters": {k: common.get("parameters", {}).get(k)
                       for k in ("mass_min", "mass_max", "mass_nbins_data")},
        "acceptance_selection": common.get("selection", {}), "event_hist": common.get("event_hist", {}),
        "wp_files": common.get("wp_files", {}),
        "fit": {k: analysis.get("fit", {}).get(k) for k in ("signal_fit_func", "bkg_fit_func")},
    }, [x for x in inputs if x.get("config_key", "").endswith(
        (".data_path", ".mc_path", ".analysisresults_path", ".spectrum_file"))], code_sha)
    return {"train": train, "wp": wp, "analysis": cache_fingerprint(config, inputs, code_sha)}


ANALYSIS_CACHE_EXISTING = {
    'src/cpp/analysis/detail/' + name + '.h' for name in
    ('Dependencies', 'RunState', 'PostFits', 'GroupPipeline', 'SpectrumSummary', 'PdfExport',
     'RatioPresentation')
} | {
    'include/h3l/plotting/Systematics.h',
    'include/h3l/fitting/MassSpectrum.h',
    'include/h3l/fitting/SignalExtraction.h',
    'src/cpp/analysis/detail/PerBinSystematics.h',
    'src/cpp/integrated_yield/SelectionTrials.h',
    'src/cpp/integrated_yield/Extrapolation.h',
}
ANALYSIS_CACHE_NEW = {
    'src/cpp/analysis/detail/SpectrumOverviews.h', 'include/h3l/fitting/SpectrumMoments.h',
    'include/h3l/fitting/GaussianUncertainty.h',
    'include/h3l/fitting/MassFitReliability.h',
    *('include/h3l/plotting/' + name + '.h' for name in ('MassFitOverview', 'MeanPt', 'MergedSpectra')),
}


def _git_source_tree(root: Path, commit: str) -> dict[str, bytes]:
    archive = subprocess.run(['git', '-C', str(root), 'archive', '--format=tar', commit],
                             check=True, capture_output=True, timeout=30).stdout
    with tarfile.open(fileobj=io.BytesIO(archive)) as tree:
        return {entry.name: tree.extractfile(entry).read() for entry in tree.getmembers()
                if entry.isfile() and entry.name.startswith(('src/', 'include/', 'entrypoints/', 'third_party/alipwg/'))
                and Path(entry.name).suffix in {'.py', '.C', '.h', '.hpp', '.cxx', '.cpp'}}


def _source_tree_sha(tree: dict[str, bytes]) -> str:
    digest = hashlib.sha256()
    for directory in ('src/', 'include/', 'entrypoints/', 'third_party/alipwg/'):
        for name in sorted(name for name in tree if name.startswith(directory)):
            digest.update(name.encode())
            digest.update(tree[name])
    return digest.hexdigest()


def _cpp_analysis_helpers_unchanged(name: str, before: bytes, after: bytes) -> bool:
    """Only the analysis Gaussian gate may change in these shared headers.

    Both headers are parsed by other stages. All remaining statements must be
    identical; changing a WP mass-fit or label function cannot acquire reuse.
    """
    functions = {
        'include/h3l/plotting/Labels.h': 'AcceptSystematicGaussianFit',
        'include/h3l/fitting/IntegralMath.h': 'AcceptGaussianFit',
    }
    function = functions.get(name)
    if function is None:
        return False
    pattern = re.compile(r'(?ms)^inline bool ' + re.escape(function) + r'\([^\{]*\{.*?^\}\n?')

    def normalize(raw: bytes) -> str | None:
        text = raw.decode()
        text = text.replace('#include "h3l/fitting/GaussianUncertainty.h"\n', '')
        text, count = pattern.subn('// analysis-only Gaussian acceptance helper\n', text)
        if count != 1:
            return None
        return '\n'.join(line.rstrip() for line in text.splitlines() if line.strip())

    old, new = normalize(before), normalize(after)
    return old is not None and old == new


def _operational_source_unchanged(name: str, before: bytes, after: bytes) -> bool:
    """Compare stage behavior outside the narrowly named source-proof hooks."""
    added = {'_git_source_tree', '_source_tree_sha', '_operational_source_unchanged',
             '_cpp_analysis_helpers_unchanged', '_verified_analysis_source_compatibility',
             '_verified_working_point_source_compatibility', '_verified_cache_source_compatibility',
             'ANALYSIS_CACHE_EXISTING', 'ANALYSIS_CACHE_NEW'}

    def normalize(raw: bytes):
        tree = ast.parse(raw)
        if name.endswith('/provenance.py'):
            tree.body = [node for node in tree.body if not
                         (isinstance(node, ast.FunctionDef) and node.name in added) and not
                         (isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in added for t in node.targets)) and not
                         (isinstance(node, ast.Import) and len(node.names) == 1 and node.names[0].name in {'ast', 'io', 'tarfile'})]
            function = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'check_cache')
            if function.args.kwonlyargs:
                if [arg.arg for arg in function.args.kwonlyargs] != ['root', 'inputs']:
                    return None
                if any(not isinstance(v, ast.Constant) or v.value is not None for v in function.args.kw_defaults):
                    return None
                function.args.kwonlyargs, function.args.kw_defaults = [], []
            hook_asts = {ast.dump(ast.parse(
                f"proof = {hook}(root, stage, producer, record, config, inputs, expected_id) if policy == 'strict' else None").body[0])
                for hook in ('_verified_analysis_source_compatibility', '_verified_cache_source_compatibility')}
            lineage_asts = {ast.dump(ast.parse(
                "if proof is not None:\n records[-1].update(provenance=" + classification +
                ", fingerprint=record['fingerprint'], consumer_fingerprint=expected_id, source_compatibility=proof)").body[0])
                for classification in ("'verified-analysis-only-source-compatibility'", "proof['classification']")}
            proof_none = ast.dump(ast.parse('proof = None').body[0])
            for node in ast.walk(function):
                if isinstance(node, ast.For) and isinstance(node.target, ast.Tuple):
                    node.body = [statement for statement in node.body if ast.dump(statement) not in ({proof_none} | lineage_asts)]
                    for statement in node.body:
                        if isinstance(statement, ast.If) and len(statement.body) == 2 and isinstance(statement.body[0], ast.Assign):
                            guard = statement.body[1]
                            if ast.dump(statement.body[0]) in hook_asts and isinstance(guard, ast.If) and ast.unparse(guard.test) == 'proof is None' and not guard.orelse:
                                statement.body = guard.body
        else:
            calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'check_cache']
            keywords = ({'root': "Path(resolved.roots['H3L_TOOLKIT_ROOT'])", 'inputs': "input_stats(resolved.data, 'all')"}
                        if name.endswith('/cli.py') else {'root': 'root', 'inputs': "input_stats(config, 'all')"})
            if len(calls) != 1:
                return None
            if calls[0].keywords:
                if {item.arg: ast.unparse(item.value) for item in calls[0].keywords} != keywords:
                    return None
                calls[0].keywords = []
        return ast.dump(tree)

    old, new = normalize(before), normalize(after)
    return old is not None and old == new


def _verified_analysis_source_compatibility(root: Path | None, stage: str, producer: str,
                                           marker: dict, config: dict, inputs: list[dict] | None,
                                           expected_id: str) -> dict | None:
    if stage != 'analysis' or root is None or inputs is None or marker.get('contract_version') != 2 or marker.get('producer') != producer:
        return None
    try:
        current = git_metadata(root)
        previous = json.loads(Path(marker['run_manifest']).read_text())
        prior_git = previous['git']
        declared_commit, new_commit = prior_git['commit'], current['commit']
        if (current.get('dirty') is not False or prior_git.get('dirty') not in (True, False)
                or Path(current['root']).resolve() != root.resolve()
                or not all(re.fullmatch('[0-9a-f]{40}', commit or '') for commit in (declared_commit, new_commit))):
            return None
        subprocess.run(['git', '-C', str(root), 'merge-base', '--is-ancestor', declared_commit, new_commit],
                       check=True, capture_output=True, timeout=15)
        new = _git_source_tree(root, new_commit)
        new_sha = _source_tree_sha(new)
        if new_sha != source_fingerprint(root):
            return None
        old_commit = declared_commit
        old = _git_source_tree(root, old_commit)
        old_sha = _source_tree_sha(old)
        if old_sha != previous['source_sha256']:
            # A dirty producer is reusable only when its *complete* recorded
            # source hash has since been captured verbatim in a real ancestor
            # commit. No producer metadata or cache marker is rewritten.
            if prior_git.get('dirty') is not True:
                return None
            candidates = subprocess.run(
                ['git', '-C', str(root), 'rev-list', '--max-count=64', '--ancestry-path',
                 declared_commit + '..' + new_commit], check=True, capture_output=True,
                text=True, timeout=15).stdout.splitlines()
            for candidate in candidates:
                candidate_tree = _git_source_tree(root, candidate)
                if _source_tree_sha(candidate_tree) == previous['source_sha256']:
                    old_commit, old, old_sha = candidate, candidate_tree, previous['source_sha256']
                    break
            else:
                return None
        changed = sorted(path for path in old.keys() | new.keys() if old.get(path) != new.get(path))
        operational = {'src/python/h3l_toolkit/' + name for name in ('provenance.py', 'runner.py', 'cli.py')}
        shared = {'include/h3l/plotting/Labels.h', 'include/h3l/fitting/IntegralMath.h'}
        for path in changed:
            if path in operational:
                if path not in old or path not in new or not _operational_source_unchanged(path, old[path], new[path]):
                    return None
            elif path in shared:
                if path not in old or path not in new or not _cpp_analysis_helpers_unchanged(path, old[path], new[path]):
                    return None
            elif path not in new or not (path in ANALYSIS_CACHE_EXISTING or (path in ANALYSIS_CACHE_NEW and path not in old)):
                return None
        completed = [item for item in previous['stages'] if item.get('stage') == producer]
        if len(completed) != 1 or completed[0].get('exit_code') != 0 or completed[0].get('dry_run') is not False or completed[0].get('status') != 'executed':
            return None
        artifact_paths = [item.get('path') for item in marker.get('artifacts', [])]
        if len(artifact_paths) != completed[0].get('produced_cache', {}).get('artifact_count') or len(set(artifact_paths)) != len(artifact_paths):
            return None
        resolved_bytes = Path(previous['config']).read_bytes()
        if hashlib.sha256(resolved_bytes).hexdigest() != previous['resolved_file_sha256'] or previous['cache_contract']['fingerprints'][producer] != marker['fingerprint']:
            return None
        if stage_cache_fingerprints(config, inputs, old_sha)[producer] != marker['fingerprint'] or stage_cache_fingerprints(config, inputs, new_sha)[producer] != expected_id:
            return None
        return {'classification': 'verified-analysis-only-source-compatibility',
                'producer_commit': declared_commit, 'producer_source_commit': old_commit,
                'producer_was_dirty': prior_git['dirty'], 'consumer_commit': new_commit,
                'producer_source_sha256': old_sha, 'consumer_source_sha256': new_sha,
                'producer_run_manifest': marker['run_manifest'], 'changed_source_paths': changed,
                'source_identity': 'complete producer source SHA matched to committed ancestor',
                'stage_config_and_inputs': 'exact producer fingerprint recomputed with producer source',
                'artifact_inventory': 'checked without rewriting producer marker'}
    except (OSError, ValueError, KeyError, TypeError, AttributeError, SyntaxError,
            StopIteration, tarfile.TarError, subprocess.SubprocessError):
        return None


def _verified_working_point_source_compatibility(root: Path | None, stage: str, producer: str,
                                                marker: dict, config: dict, inputs: list[dict] | None,
                                                expected_id: str) -> dict | None:
    """Reuse only a complete, clean training producer after WP-owned changes.

    The original producer and all three markers remain immutable. Unlike the
    analysis-only bridge, this path does not accept dirty producer snapshots,
    subset views, config changes, or an old WP producer.
    """
    if (stage not in {'wp', 'analysis'} or producer != 'train' or root is None or inputs is None
            or marker.get('contract_version') != 2 or marker.get('producer') != 'train'
            or marker.get('cache_subset_view') or marker.get('cache_shared_both_charge_view')):
        return None
    try:
        from .contracts import bin_labels

        current = git_metadata(root)
        previous = json.loads(Path(marker['run_manifest']).read_bytes())
        prior_git = previous['git']
        old_commit, new_commit = prior_git['commit'], current['commit']
        if (current.get('dirty') is not False or prior_git.get('dirty') is not False
                or Path(current['root']).resolve() != root.resolve()
                or Path(prior_git['root']).resolve() != root.resolve()
                or not all(re.fullmatch('[0-9a-f]{40}', commit or '') for commit in (old_commit, new_commit))):
            return None
        subprocess.run(['git', '-C', str(root), 'merge-base', '--is-ancestor', old_commit, new_commit],
                       check=True, capture_output=True, timeout=15)
        old, new = _git_source_tree(root, old_commit), _git_source_tree(root, new_commit)
        old_sha, new_sha = _source_tree_sha(old), _source_tree_sha(new)
        if old_sha != previous['source_sha256'] or new_sha != source_fingerprint(root):
            return None
        changed = sorted(path for path in old.keys() | new.keys() if old.get(path) != new.get(path))
        wp_changed = []
        for path in changed:
            if path == 'src/python/h3l_toolkit/provenance.py':
                if path not in old or path not in new or not _operational_source_unchanged(path, old[path], new[path]):
                    return None
            elif (path.startswith('src/cpp/working_point/')
                  or path == 'include/h3l/working_point/WorkingPoint.h'):
                if path not in new:
                    return None
                wp_changed.append(path)
            else:
                return None
        if not wp_changed:
            return None
        if (previous.get('stage') not in {'train', 'all'} or previous.get('status') != 'executed'
                or previous.get('exit_code') != 0 or previous.get('dry_run') is not False
                or previous.get('cache_policy') != 'strict' or previous['cache_contract'].get('version') != 2):
            return None
        completed = [item for item in previous['stages'] if item.get('stage') == 'train']
        if (len(completed) != 1 or completed[0].get('status') != 'executed'
                or completed[0].get('exit_code') != 0 or completed[0].get('dry_run') is not False):
            return None
        resolved_bytes = Path(previous['config']).read_bytes()
        resolved = json.loads(resolved_bytes)
        if (hashlib.sha256(resolved_bytes).hexdigest() != previous['resolved_file_sha256']
                or resolved != config or fingerprint(resolved) != previous['config_sha256']
                or config.get('execution', {}).get('mc_closure_test')):
            return None
        all_inputs = input_stats(config, 'all')
        if (inputs != all_inputs or previous['input_files'] != input_stats(resolved, previous['stage'])):
            return None
        old_ids = stage_cache_fingerprints(resolved, all_inputs, old_sha)
        new_ids = stage_cache_fingerprints(config, all_inputs, new_sha)
        if (previous['cache_contract']['fingerprints'] != old_ids
                or marker.get('fingerprint') != old_ids['train'] or expected_id != new_ids['train']):
            return None
        labels = bin_labels(resolved, modes(resolved)['training_mode'])
        if not labels or len(set(labels)) != len(labels) or marker.get('expected_bin_labels') != labels:
            return None
        paths = resolved['common']['path']
        snapshots = combined_path(resolved, paths['snapshot_dir'], snapshot=True)
        models = combined_path(resolved, paths['model_dir'])
        wp = combined_path(resolved, paths['wp_dir'])
        directories = (snapshots, models, wp)
        if len({directory.resolve() for directory in directories}) != 3:
            return None
        markers = [str(directory / '.h3l-cache-train.json') for directory in directories]
        expected_paths = []
        for label in labels:
            expected_paths.extend(str(path) for path in (
                snapshots / f'data_{label}.root', snapshots / f'mc_{label}.root',
                models / f'Model_BDT_{label}.pkl', models / f'Model_BDT_{label}.json',
                wp / f'score_efficiency_array_{label}.txt'))
        produced = completed[0].get('produced_cache', {})
        inventory = marker.get('artifacts', [])
        if (produced.get('status') != 'fingerprinted' or produced.get('markers') != markers
                or produced.get('artifact_count') != len(expected_paths)
                or [item.get('path') for item in inventory] != expected_paths
                or len(set(expected_paths)) != len(expected_paths)
                or any(json.loads(Path(path).read_bytes()) != marker for path in markers)):
            return None
        for item in inventory:
            now = file_stat(item['path'])
            if (item.get('status') != 'present' or now.get('status') != 'present' or not now.get('size')
                    or any(now.get(key) != item.get(key) for key in ('size', 'mtime_ns', 'device', 'inode'))):
                return None
        return {'classification': 'verified-working-point-only-source-compatibility',
                'producer_commit': old_commit, 'producer_source_commit': old_commit,
                'producer_was_dirty': False, 'consumer_commit': new_commit,
                'producer_source_sha256': old_sha, 'consumer_source_sha256': new_sha,
                'producer_run_manifest': marker['run_manifest'], 'changed_source_paths': changed,
                'source_identity': 'clean complete producer source SHA matched to committed ancestor',
                'stage_config_and_inputs': 'exact full resolved config and recomputed complete input fingerprints',
                'artifact_inventory': 'complete original train inventory checked; no producer marker rewritten',
                'training_bins': len(labels), 'training_artifacts': len(expected_paths),
                'training_marker_count': len(markers), 'training_executed': False}
    except (OSError, ValueError, KeyError, TypeError, AttributeError, SyntaxError,
            StopIteration, tarfile.TarError, subprocess.SubprocessError):
        return None


def _verified_cache_source_compatibility(root: Path | None, stage: str, producer: str,
                                       marker: dict, config: dict, inputs: list[dict] | None,
                                       expected_id: str) -> dict | None:
    proof = _verified_analysis_source_compatibility(root, stage, producer, marker, config, inputs, expected_id)
    if proof is not None:
        return proof
    return _verified_working_point_source_compatibility(root, stage, producer, marker, config, inputs, expected_id)


def check_cache(config: dict, stage: str, expected: str | dict[str, str], policy: str,
                *, root: Path | None = None, inputs: list[dict] | None = None) -> list[dict]:
    if is_charge_ratio(config):
        return _check_charge_ratio_cache(config, stage, policy, root=root)
    if stage == "train":
        return []
    paths = config["common"]["path"]
    required = [("snapshot_dir", "train")]
    if stage == "wp":
        if not config.get("execution", {}).get("mc_closure_test"):
            required.extend((("model_dir", "train"), ("wp_dir", "train")))
    elif modes(config)["analysis_mode"] != "topology_spectrum":
        required.append(("wp_dir", "wp"))
    records = []
    for key, producer in required:
        expected_id = expected[producer] if isinstance(expected, dict) else expected
        directory = combined_path(config, paths[key], snapshot=key == "snapshot_dir")
        marker = directory / f".h3l-cache-{producer}.json"
        if not directory.is_dir():
            raise ConfigError(f"missing cache directory: {directory}")
        if not marker.exists():
            if policy != "legacy":
                raise ConfigError(f"unproven cache: {marker}; use --cache-policy legacy only for explicit legacy validation")
            records.append({"directory": str(directory), "producer": producer, "provenance": "unknown",
                            "reuse_authorization": "explicit-legacy", "fingerprint": None})
            continue
        try:
            record = json.loads(marker.read_text())
        except (OSError, ValueError) as exc:
            raise ConfigError(f"invalid cache provenance {marker}: {exc}") from exc
        proof = None
        if record.get("fingerprint") != expected_id or record.get("producer") != producer:
            proof = _verified_cache_source_compatibility(root, stage, producer, record, config, inputs, expected_id) if policy == 'strict' else None
            if proof is None:
                raise ConfigError(f"cache fingerprint mismatch: {marker}; legacy permission cannot bypass a known mismatch")
        artifacts = record.get("artifacts")
        if not isinstance(artifacts, list) or not artifacts:
            raise ConfigError(f"cache has no verified artifact inventory: {marker}")
        for artifact in artifacts:
            current = file_stat(artifact.get("path", ""))
            if current.get("status") != "present" or any(current.get(k) != artifact.get(k) for k in ("size", "mtime_ns")):
                raise ConfigError(f"cached artifact changed or missing: {artifact.get('path')}")
        records.append({"directory": str(directory), "producer": producer, "provenance": "fingerprinted",
                        "fingerprint": expected_id, "manifest": str(marker)})
        if proof is not None:
            records[-1].update(provenance=proof['classification'],
                               fingerprint=record['fingerprint'], consumer_fingerprint=expected_id,
                               source_compatibility=proof)
    return records


def _check_charge_ratio_cache(config: dict, stage: str, policy: str, *, root: Path | None) -> list[dict]:
    children = charge_configs(config, stage=stage)
    if root is None:
        raise ConfigError("charge ratio cache validation requires the toolkit root to recompute species producer fingerprints")
    from .contracts import bin_labels, wp_filename

    code_sha = source_fingerprint(root)
    records = []
    for charge, child in children.items():
        child_inputs = input_stats(child, "all")
        identities = stage_cache_fingerprints(child, child_inputs, code_sha)
        checked = check_cache(child, "analysis", identities, policy, root=root, inputs=child_inputs)
        for record in checked:
            if record["provenance"] != "unknown":
                marker_path = Path(record["manifest"])
                marker = json.loads(marker_path.read_text())
                producer = record["producer"]
                routed = modes(child)
                labels = bin_labels(child, routed["training_mode" if producer == "train" else "wp_mode"])
                paths = child["common"]["path"]
                snapshots = combined_path(child, paths["snapshot_dir"], snapshot=True)
                models = combined_path(child, paths["model_dir"])
                wp = combined_path(child, paths["wp_dir"])
                if producer == "train":
                    expected_paths = []
                    closure = bool(child.get("execution", {}).get("mc_closure_test"))
                    for label in labels:
                        expected_paths.extend((snapshots / f"data_{label}.root", snapshots / f"mc_{label}.root"))
                        if not closure:
                            expected_paths.extend((models / f"Model_BDT_{label}.pkl", models / f"Model_BDT_{label}.json",
                                                   wp / f"score_efficiency_array_{label}.txt"))
                else:
                    expected_paths = [wp / wp_filename(child, routed["wp_mode"])]
                actual_paths = [item.get("path") for item in marker["artifacts"]]
                if (marker.get("contract_version") != 2 or not labels or marker.get("expected_bin_labels") != labels
                        or len(actual_paths) != len(set(actual_paths))
                        or set(actual_paths) != {str(path) for path in expected_paths}):
                    raise ConfigError(f"{charge}: incomplete species cache inventory: {marker_path}")
            records.append({**record, "species": charge})
    return records
