#!/usr/bin/env python3
"""Audited, additive single-bin training in an existing complete cen_pt cache.

This explicit campaign operation does not relax the ordinary runner's overwrite
or fingerprint guards. A complete old producer is verified before training; only
one new bin is executed, and the complete union is attested with reused/new
lineage. No full-retraining or numerical-validation claim is made.
"""
from __future__ import annotations

import argparse
import copy
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src/python'))

from h3l_toolkit.config import ConfigError, combined_path, fingerprint
from h3l_toolkit.contracts import bin_labels, record_cache
from h3l_toolkit.preflight import modes
from h3l_toolkit.provenance import (atomic_json, check_cache, file_stat, input_stats,
                                   lock, source_fingerprint, stage_cache_fingerprints)
from h3l_toolkit.runner import command_for, ensure_write_scope, write_targets


def _read(path):
    return json.loads(Path(path).read_text())


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _training_inputs(config):
    return [r for r in input_stats(config, 'all')
            if r.get('config_key', '').endswith(('.data_path', '.mc_path'))]


def _directories(config):
    paths = config['common']['path']
    return [combined_path(config, paths[k], snapshot=k == 'snapshot_dir')
            for k in ('snapshot_dir', 'model_dir', 'wp_dir')]


def _artifacts(config, labels):
    snapshots, models, wp = _directories(config)
    return [str(p) for label in labels for p in (
        snapshots / f'data_{label}.root', snapshots / f'mc_{label}.root',
        models / f'Model_BDT_{label}.pkl', models / f'Model_BDT_{label}.json',
        wp / f'score_efficiency_array_{label}.txt')]


def _supported(config):
    if modes(config)['training_mode'] not in ('cen_pt', 'bdt_spectrum'):
        raise ConfigError('incremental attestation supports only cen_pt training')
    if config.get('execution', {}).get('mc_closure_test'):
        raise ConfigError('incremental training does not attest closure inputs')
    block = config.get('preprocess', {}).get('bdt', {})
    unsupported = [k for k, v in block.items() if v and (k.startswith('target_') or k in {
        'pt_bin', 'ct_bin', 'periods', 'use_split_matter_antimatter', 'snapshot_dir',
        'trained_data_dir', 'model_dir', 'WP_dir', 'score_eff_dir', 'out_dir',
        'cen_bins', 'pt_bins', 'ct_bins', 'ct_bins_by_rad', 'pt_bins_by_centrality',
        'ct_bins_single', 'skip_existing_training_outputs'})]
    if unsupported:
        raise ConfigError('full config has targeted/overridden training keys: ' + ', '.join(unsupported))
    labels = bin_labels(config, modes(config)['training_mode'])
    if not labels or len(set(labels)) != len(labels):
        raise ConfigError('full training bin plan is empty or duplicated')
    return labels


def _producer(producer_manifest, root):
    previous = _read(producer_manifest)
    if previous.get('dry_run') is not False:
        raise ConfigError('old producer must be a real run')
    stages = [s for s in previous.get('stages', []) if s.get('stage') == 'train']
    if len(stages) != 1 or stages[0].get('status') != 'executed' or stages[0].get('exit_code') != 0 or stages[0].get('dry_run') is not False:
        raise ConfigError('old producer has no successful real training stage')
    old_path = Path(previous['config'])
    if _sha(old_path) != previous.get('resolved_file_sha256'):
        raise ConfigError('old resolved configuration digest changed')
    old = _read(old_path)
    if fingerprint(old) != previous.get('config_sha256'):
        raise ConfigError('old resolved configuration identity is invalid')
    old_labels = _supported(old)
    code_sha = source_fingerprint(root)
    if code_sha != previous.get('source_sha256'):
        raise ConfigError('training source differs from the old producer; no incremental adoption permitted')
    current_inputs = _training_inputs(old)
    recorded_inputs = [r for r in previous.get('input_files', [])
                       if r.get('config_key', '').endswith(('.data_path', '.mc_path'))]
    if not current_inputs or current_inputs != recorded_inputs or any(r.get('status') != 'present' for r in current_inputs):
        raise ConfigError('old producer training input inventory changed or is unavailable')
    identities = stage_cache_fingerprints(old, input_stats(old, 'all'), code_sha)
    if identities['train'] != previous['cache_contract']['fingerprints']['train']:
        raise ConfigError('old training fingerprint cannot be reproduced')
    check_cache(old, 'wp', identities, 'strict', root=root, inputs=input_stats(old, 'all'))
    markers = []
    expected = _artifacts(old, old_labels)
    for directory in _directories(old):
        path = directory / '.h3l-cache-train.json'
        marker = _read(path)
        if (Path(marker.get('run_manifest', '')).resolve() != Path(producer_manifest).resolve()
                or marker.get('contract_version') != 2 or marker.get('producer') != 'train'
                or marker.get('expected_bin_labels') != old_labels
                or [a.get('path') for a in marker.get('artifacts', [])] != expected
                or stages[0].get('produced_cache', {}).get('artifact_count') != len(expected)):
            raise ConfigError('old producer marker does not attest the complete original bin inventory')
        for artifact in marker['artifacts']:
            if file_stat(artifact['path']) != artifact:
                raise ConfigError('old artifact identity changed: ' + artifact['path'])
        markers.append({'path': str(path), 'sha256': _sha(path), 'record': marker})
    return previous, old, old_labels, markers, current_inputs


def prepare_incremental_training(producer_manifest, config_file, root, evidence_path):
    """Validate the full old cache and prepare exactly one additive targeted bin."""
    producer_manifest, config_file, root, evidence_path = map(Path, (producer_manifest, config_file, root, evidence_path))
    reserved = [evidence_path, *(evidence_path.parent / name for name in (
        'targeted_training.json', 'targeted_resolved_config.json', 'targeted_training.log', 'incremental_train_manifest.json'))]
    if any(path.exists() for path in reserved):
        raise ConfigError('incremental evidence or execution outputs already exist; refusing overwrite')
    previous, old, old_labels, markers, inputs = _producer(producer_manifest, root)
    new = _read(config_file)
    new_labels = _supported(new)
    added = [label for label in new_labels if label not in old_labels]
    if len(added) != 1 or [label for label in new_labels if label in old_labels] != old_labels:
        raise ConfigError('incremental plan must retain every old bin in order and add exactly one bin')
    # Only the active bin grid may change in the training contract. This retains
    # selections, calibrations, overrides, sampling, seeds, periods and inputs.
    old_projection, new_projection = copy.deepcopy(old), copy.deepcopy(new)
    for config in (old_projection, new_projection):
        for key in ('cen_bins', 'pt_bins_by_centrality'):
            config['common']['binning'].pop(key, None)
    code_sha = source_fingerprint(root)
    if (stage_cache_fingerprints(old_projection, input_stats(old, 'all'), code_sha)['train'] !=
            stage_cache_fingerprints(new_projection, input_stats(new, 'all'), code_sha)['train']):
        raise ConfigError('existing-bin training policy, selection, calibration or inputs changed')
    if _training_inputs(new) != inputs or _directories(new) != _directories(old):
        raise ConfigError('training inputs or cache directories changed')
    new_artifacts = _artifacts(new, added)
    if any(Path(p).exists() for p in new_artifacts):
        raise ConfigError('new bin artifacts already exist; refusing to overwrite partial/unattested outputs')
    work = Path(previous['roots']['H3L_WORK_ROOT']).resolve()
    ensure_write_scope(write_targets(new, 'train'), root.resolve(), work, evidence_path.parent.resolve())
    # Labels encode the two numerical intervals and optional species suffix.
    fields = added[0].split('_')
    cen_range = [float(fields[1]), float(fields[2])]
    pt_range = [float(fields[4]), float(fields[5])]
    targeted = copy.deepcopy(new)
    targeted['preprocess']['bdt'].update(target_cen_ranges=[cen_range], target_pt_ranges=[pt_range])
    proof = {'schema_version': 1, 'classification': 'prepared-additive-single-bin-training',
             'root': str(root.resolve()), 'work': str(work), 'producer_manifest': str(producer_manifest.resolve()),
             'producer_manifest_sha256': _sha(producer_manifest), 'full_config_file': str(config_file.resolve()),
             'full_config_file_sha256': _sha(config_file), 'full_config': new,
             'source_sha256': code_sha, 'utility_sha256': _sha(__file__), 'training_inputs': inputs, 'old_markers': markers,
             'reused_bin_labels': old_labels, 'added_bin_labels': added, 'new_artifacts': new_artifacts,
             'targeted_config': targeted, 'targeted_config_sha256': fingerprint(targeted),
             'created_unix': time.time(), 'full_retraining': False, 'scientifically_validated': False}
    atomic_json(evidence_path, proof)
    evidence_path.chmod(0o444)
    return proof


def _verify(evidence_path):
    proof = _read(evidence_path)
    root = Path(proof['root'])
    if (_sha(proof['producer_manifest']) != proof['producer_manifest_sha256'] or
            _sha(proof['full_config_file']) != proof['full_config_file_sha256'] or
            _read(proof['full_config_file']) != proof['full_config'] or
            source_fingerprint(root) != proof['source_sha256'] or
            _sha(__file__) != proof['utility_sha256'] or
            _training_inputs(proof['full_config']) != proof['training_inputs']):
        raise ConfigError('incremental source, inputs or immutable configuration evidence changed')
    _, _, old_labels, old_markers, old_inputs = _producer(Path(proof['producer_manifest']), root)
    if old_labels != proof['reused_bin_labels'] or old_markers != proof['old_markers'] or old_inputs != proof['training_inputs']:
        raise ConfigError('old producer lineage evidence changed')
    full_labels = _supported(proof['full_config'])
    if [x for x in full_labels if x not in old_labels] != proof['added_bin_labels'] or len(proof['added_bin_labels']) != 1:
        raise ConfigError('added bin evidence changed')
    expected_target = copy.deepcopy(proof['full_config'])
    parts = proof['added_bin_labels'][0].split('_')
    expected_target['preprocess']['bdt'].update(target_cen_ranges=[[float(parts[1]), float(parts[2])]], target_pt_ranges=[[float(parts[4]), float(parts[5])]])
    if expected_target != proof['targeted_config'] or _artifacts(proof['full_config'], proof['added_bin_labels']) != proof['new_artifacts']:
        raise ConfigError('targeted bin evidence changed')
    for marker in proof['old_markers']:
        if _sha(marker['path']) != marker['sha256']:
            raise ConfigError('old cache marker changed during incremental training')
        for artifact in marker['record']['artifacts']:
            if file_stat(artifact['path']) != artifact:
                raise ConfigError('reused artifact changed during incremental training: ' + artifact['path'])
    if fingerprint(proof['targeted_config']) != proof['targeted_config_sha256']:
        raise ConfigError('targeted configuration evidence is invalid')
    return proof


def _locks(proof, stack):
    for target in write_targets(proof['full_config'], 'train'):
        key = hashlib.sha256(str(target).encode()).hexdigest()
        stack.enter_context(lock(Path(proof['work']) / '.locks' / f'{key}.lock'))


def execute_targeted_training(evidence_path, *, python=None):
    """Run the existing training entry point for the prepared bin and record it."""
    evidence_path = Path(evidence_path)
    record_path = evidence_path.parent / 'targeted_training.json'
    if record_path.exists():
        raise ConfigError('targeted training record already exists')
    proof = _verify(evidence_path)
    with ExitStack() as stack:
        _locks(proof, stack)
        proof = _verify(evidence_path)
        if any(Path(p).exists() for p in proof['new_artifacts']):
            raise ConfigError('new bin artifacts appeared after preparation')
        config_path = evidence_path.parent / 'targeted_resolved_config.json'
        atomic_json(config_path, proof['targeted_config'])
        config_path.chmod(0o444)
        command = command_for(Path(proof['root']), config_path, 'train', modes(proof['targeted_config']),
                              python or os.environ.get('PYTHON_EXECUTABLE', sys.executable), '')
        log = evidence_path.parent / 'targeted_training.log'
        record = {'classification': 'executed-targeted-incremental-training', 'command': command,
                  'config': str(config_path), 'resolved_file_sha256': _sha(config_path),
                  'config_sha256': proof['targeted_config_sha256'], 'evidence_sha256': _sha(evidence_path),
                  'source_sha256': proof['source_sha256'], 'added_bin_labels': proof['added_bin_labels'],
                  'stage': 'train', 'dry_run': False, 'status': 'running', 'started_unix': time.time()}
        atomic_json(record_path, record)
        env = dict(os.environ)
        env['MPLCONFIGDIR'] = str(evidence_path.parent / 'cache/matplotlib')
        env['XDG_CACHE_HOME'] = str(evidence_path.parent / 'cache/xdg')
        env['ROOT_RDF_SNAPSHOT_INFO'] = env.get('ROOT_RDF_SNAPSHOT_INFO', '0')
        with log.open('w') as stream:
            result = subprocess.run(command, cwd=proof['root'], env=env, stdout=stream, stderr=subprocess.STDOUT, check=False)
        record.update(status='executed' if result.returncode == 0 else 'failed', exit_code=result.returncode,
                      ended_unix=time.time(), log=str(log), log_sha256=_sha(log))
        record['new_artifacts'] = [file_stat(p) for p in proof['new_artifacts']]
        if result.returncode == 0:
            target_id = stage_cache_fingerprints(proof['targeted_config'], input_stats(proof['targeted_config'], 'all'), proof['source_sha256'])['train']
            record['produced_cache'] = record_cache(proof['targeted_config'], 'train', target_id, record_path)
            if record['produced_cache']['status'] != 'not-attested':
                raise ConfigError('targeted training must not attest a complete cache')
        atomic_json(record_path, record)
        _verify(evidence_path)
        if result.returncode:
            raise ConfigError('targeted training failed; see ' + str(log))
    return record_path


def attest_incremental_training(evidence_path):
    """Publish a complete cache with explicit reused+new lineage after rechecking."""
    evidence_path = Path(evidence_path)
    manifest_path = evidence_path.parent / 'incremental_train_manifest.json'
    if manifest_path.exists():
        raise ConfigError('incremental attestation manifest already exists')
    proof = _verify(evidence_path)
    with ExitStack() as stack:
        _locks(proof, stack)
        proof = _verify(evidence_path)
        record_path = evidence_path.parent / 'targeted_training.json'
        record = _read(record_path)
        config_path = evidence_path.parent / 'targeted_resolved_config.json'
        command = command_for(Path(proof['root']), config_path, 'train', modes(proof['targeted_config']), record['command'][0], '')
        if (record.get('status') != 'executed' or record.get('exit_code') != 0 or record.get('dry_run') is not False
                or record.get('evidence_sha256') != _sha(evidence_path)
                or record.get('source_sha256') != proof['source_sha256']
                or record.get('config_sha256') != proof['targeted_config_sha256']
                or record.get('resolved_file_sha256') != _sha(config_path)
                or _read(config_path) != proof['targeted_config'] or record.get('command') != command
                or record.get('produced_cache', {}).get('status') != 'not-attested'
                or record.get('log_sha256') != _sha(record['log'])):
            raise ConfigError('targeted execution evidence is incomplete or changed')
        new_inventory = [file_stat(p) for p in proof['new_artifacts']]
        if new_inventory != record.get('new_artifacts'):
            raise ConfigError('new bin artifact changed after targeted execution')
        if any(a.get('status') != 'present' or not a.get('size') for a in new_inventory):
            raise ConfigError('new bin five-piece artifact inventory is incomplete')
        config = proof['full_config']
        identities = stage_cache_fingerprints(config, input_stats(config, 'all'), proof['source_sha256'])
        lineage = {'classification': 'incremental-single-bin-training', 'full_retraining': False,
                   'reused_bin_labels': proof['reused_bin_labels'], 'trained_bin_labels': proof['added_bin_labels'],
                   'utility_sha256': proof['utility_sha256'],
                   'producer_manifest': proof['producer_manifest'], 'producer_manifest_sha256': proof['producer_manifest_sha256'],
                   'evidence': str(evidence_path), 'evidence_sha256': _sha(evidence_path),
                   'targeted_record': str(record_path), 'targeted_record_sha256': _sha(record_path),
                   'new_artifacts': new_inventory}
        stage = {'stage': 'train', 'dry_run': False, 'status': 'executed', 'exit_code': 0,
                 'execution_kind': 'incremental-reuse-plus-targeted-training'}
        manifest = {'schema_version': 1, 'classification': lineage['classification'],
                    'config': proof['full_config_file'], 'resolved_file_sha256': proof['full_config_file_sha256'],
                    'config_sha256': fingerprint(config), 'source_sha256': proof['source_sha256'],
                    'input_files': input_stats(config, 'all'), 'cache_contract': {'version': 2, 'fingerprints': identities},
                    'roots': {'H3L_TOOLKIT_ROOT': proof['root'], 'H3L_WORK_ROOT': proof['work']},
                    'dry_run': False, 'status': 'attesting', 'stages': [stage], 'incremental_training': lineage,
                    'full_retraining': False, 'scientifically_validated': False}
        atomic_json(manifest_path, manifest)
        result = record_cache(config, 'train', identities['train'], manifest_path)
        if result['status'] != 'fingerprinted':
            raise ConfigError('full incremental union could not be attested')
        for marker_path in result['markers']:
            marker = _read(marker_path)
            marker['incremental_training'] = lineage
            atomic_json(Path(marker_path), marker)
        stage['produced_cache'] = result
        manifest.update(status='executed', exit_code=0, completed_unix=time.time())
        atomic_json(manifest_path, manifest)
        return {'manifest': str(manifest_path), 'incremental_training': lineage, **result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--producer-manifest', type=Path, required=True)
    parser.add_argument('--config-file', type=Path, required=True)
    parser.add_argument('--record-dir', type=Path, required=True)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    evidence = args.record_dir.resolve() / 'incremental_evidence.json'
    prepare_incremental_training(args.producer_manifest, args.config_file, args.root, evidence)
    execute_targeted_training(evidence)
    print(json.dumps(attest_incremental_training(evidence), indent=2), flush=True)


if __name__ == '__main__':
    try:
        main()
    except (ConfigError, OSError, ValueError, KeyError) as exc:
        print(f'Incremental training rejected: {exc}', file=sys.stderr)
        raise SystemExit(2)
