"""Versioned authoring layers compiled into the existing physics JSON contract."""

from __future__ import annotations

import copy
import math
from pathlib import Path
import re

from .config_formats import ConfigError


MODES = {'bdt_spectrum', 'topology_spectrum', 'ct_single', 'pt_single', 'pt_ct', 'rad_ct'}
META = {'config_version', 'run', 'datasets', 'mode_defaults', 'run_presets', 'period_defaults', 'overrides',
        'binning_presets', 'fit_parameter_templates', 'compatibility'}
MODULES = {'training', 'working_point', 'selection', 'binning', 'calibration', 'fit', 'corrections', 'systematics', 'paths'}
BACKEND = {'common', 'execution', 'preprocess', 'analysis', 'checks', 'output', '$schema', 'runtime'}
DATA_KEYS = {'data_path', 'analysisresults_path', 'mc_path'}
INEFFECTIVE = {('preprocess', 'wp', 'signal_window_sigma'),
               ('preprocess', 'wp', 'max_sideband_rel_diff'),
               ('analysis', 'selection', 'add_performance'),
               ('output', 'root_layout_version'), ('output', 'write_csv_summary'), ('output', 'write_pdf')}
BIN_KEYS = {'cen_bins', 'related_multiplicity_center', 'related_multiplicity_uncertainty',
            'pt_bins_by_centrality', 'pt_bins', 'ct_bins_by_pt', 'ct_bins_single',
            'pt_bins_single', 'rad_bins', 'ct_bins_by_rad'}


def origins_for(value, source: Path, prefix=()):
    result = {prefix: source}
    if isinstance(value, dict):
        for key, child in value.items():
            result.update(origins_for(child, source, prefix + (key,)))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            result.update(origins_for(child, source, prefix + (index,)))
    return result


def merge(base, overlay, origins, incoming, prefix=()):
    for key, value in overlay.items():
        pointer = prefix + (key,)
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            merge(base[key], value, origins, incoming, pointer)
            origins[pointer] = incoming.get(pointer, origins.get(pointer))
        else:
            base[key] = copy.deepcopy(value)
            for old in list(origins):
                if old[:len(pointer)] == pointer:
                    del origins[old]
            origins.update({p: src for p, src in incoming.items() if p[:len(pointer)] == pointer})


def leaf_values(value, prefix=()):
    if isinstance(value, dict) and value:
        for key, child in value.items():
            yield from leaf_values(child, prefix + (key,))
    else:
        yield prefix, value


def mode_name(value):
    if not isinstance(value, str):
        raise ConfigError('configuration mode must be a string')
    value = {'cen_pt': 'bdt_spectrum'}.get(value, value)
    if value not in MODES:
        raise ConfigError(f"unsupported configuration mode {value!r}")
    return value


def require_object(value, label):
    if not isinstance(value, dict):
        raise ConfigError(f"{label} must be an object")
    return value


def require_bool(value, label):
    if not isinstance(value, bool):
        raise ConfigError(f"{label} must be true or false")
    return value


def _rebased(origins, before, after, value, fallback):
    result = origins_for(value, origins.get(before, fallback), after)
    for pointer, source in origins.items():
        if pointer[:len(before)] == before:
            result[after + pointer[len(before):]] = source
    return result


class Layers:
    def __init__(self, data, origins, source):
        self.source = source
        self.origins = copy.deepcopy(origins)
        self.meta = {key: data.get(key) for key in META}
        self.data = {key: copy.deepcopy(value) for key, value in data.items() if key not in META}
        self.trace = []
        self.warnings = []
        def bank(key):
            value = self.meta[key]
            return require_object({} if value is None else value, key)

        self.run = bank('run')
        allowed = {'mode', 'periods', 'matter', 'systematics', 'mc_closure_test',
                   'split_matter_antimatter', 'save_pdf', 'stages', 'name', 'preset'}
        if set(self.run) - allowed:
            raise ConfigError(f"unknown run fields: {sorted(set(self.run) - allowed)}")
        execution = self.data.get('execution', {})
        self.mode = mode_name(self.run.get('mode', execution.get('analysis_mode', 'bdt_spectrum')))
        self.catalog = copy.deepcopy(bank('datasets'))
        self.catalog_origins = {}
        if not self.catalog:
            for index, item in enumerate(self.data.get('common', {}).get('periods', [])):
                tag = item.get('tag')
                if tag in self.catalog:
                    raise ConfigError(f"duplicate dataset tag {tag!r}")
                self.catalog[tag] = {key: value for key, value in item.items() if key != 'tag'}
                self.catalog_origins.update(_rebased(origins, ('common', 'periods', index),
                                                    ('datasets', tag), item, source))
        else:
            self.catalog_origins = {p: s for p, s in origins.items() if p[:1] == ('datasets',)}
        for tag, item in self.catalog.items():
            if not isinstance(tag, str) or not tag:
                raise ConfigError('dataset tags must be nonempty strings')
            require_object(item, f'datasets.{tag}')
            if set(item) - DATA_KEYS or DATA_KEYS - set(item):
                raise ConfigError(f'datasets.{tag} requires exactly {sorted(DATA_KEYS)}')
        selected = self.run.get('periods')
        if selected is not None:
            if not isinstance(selected, list) or not selected or any(not isinstance(x, str) for x in selected):
                raise ConfigError('run.periods must be a nonempty list of dataset tags')
            if len(set(selected)) != len(selected):
                raise ConfigError('run.periods contains duplicate tags')
            missing = set(selected) - set(self.catalog)
            if missing:
                raise ConfigError(f'unknown datasets: {sorted(missing)}')
            self.periods = selected
        elif execution.get('combine_period'):
            self.periods = [item['tag'] for item in self.data.get('common', {}).get('periods', [])]
            if not self.periods:
                self.periods = list(self.catalog)
        else:
            self.periods = [self.data.get('common', {}).get('tags', {}).get('period', '')]
        self.combined = len(self.periods) > 1 if selected is not None else bool(execution.get('combine_period'))
        self.presets = bank('binning_presets')
        self.templates = bank('fit_parameter_templates')
        self.mode_defaults = bank('mode_defaults')
        self.run_presets = bank('run_presets')
        self.period_defaults = bank('period_defaults')
        self.compatibility = bank('compatibility')

    def _put(self, target, pointer, value, incoming, before, after, source):
        node = target
        for key in pointer[:-1]:
            node = node.setdefault(key, {})
        node[pointer[-1]] = copy.deepcopy(value)
        incoming.update(_rebased(self.origins if after is None else after,
                                 before, pointer, value, source))

    def _preset(self, name, active=()):
        if not isinstance(name, str) or name not in self.presets:
            raise ConfigError(f'unknown binning preset {name!r}')
        if name in active:
            raise ConfigError(f'binning preset cycle: {" -> ".join((*active, name))}')
        block = copy.deepcopy(require_object(self.presets[name], f'binning_presets.{name}'))
        result, result_origins = {}, {}
        parents = block.pop('preset', [])
        if not isinstance(parents, (str, list)):
            raise ConfigError(f'binning_presets.{name}.preset must be a name or list')
        for parent in [parents] if isinstance(parents, str) else parents:
            inherited, inherited_origins = self._preset(parent, (*active, name))
            merge(result, inherited, result_origins, inherited_origins)
        merge(result, block, result_origins,
              _rebased(self.origins, ('binning_presets', name), (), block, self.source))
        return result, result_origins

    def normalise(self, overlay, incoming, source, *, allow_compat=False):
        require_object(overlay, 'configuration layer')
        unknown = set(overlay) - BACKEND - MODULES - {'dataset'}
        if unknown:
            raise ConfigError(f'unknown configuration fields: {sorted(unknown)}')
        result = {key: copy.deepcopy(value) for key, value in overlay.items() if key in BACKEND}
        out_origins = {p: s for p, s in incoming.items() if p and p[0] in BACKEND}
        if not allow_compat:
            for pointer, _ in leaf_values(result):
                if pointer in INEFFECTIVE:
                    raise ConfigError(f'{".".join(pointer)} is an ineffective legacy field; do not use it as a control')
        mapping = {'training': ('preprocess', 'bdt'), 'working_point': ('preprocess', 'wp'),
                   'fit': ('analysis', 'fit'), 'corrections': ('analysis', 'corrections'),
                   'systematics': ('analysis', 'systematics'),
                   'paths': ('common', 'path'), 'selection': ('__selection__',),
                   'dataset': ('__dataset__',)}
        for name, pointer in mapping.items():
            if name not in overlay:
                continue
            block = require_object(overlay[name], name)
            if name == 'working_point' and set(block) & {'signal_window_sigma', 'max_sideband_rel_diff'}:
                raise ConfigError('working_point contains an ineffective legacy control')
            nested = {}
            self._put(nested, pointer, block, out_origins, (name,), incoming, source)
            merge(result, nested, out_origins,
                  _rebased(incoming, (name,), pointer, block, source))
        if 'calibration' in overlay:
            block = require_object(overlay['calibration'], 'calibration')
            if set(block) - {'tpc', 'its'}:
                raise ConfigError(f'unknown calibration controls: {sorted(set(block) - {"tpc", "its"})}')
            for key, value in block.items():
                value = require_bool(value, f'calibration.{key}')
                self._put(result, ('preprocess', 'bdt', f'use_calibrated_{key}_nsigma'), value,
                          out_origins, ('calibration', key), incoming, source)
        if 'binning' in overlay:
            block = copy.deepcopy(require_object(overlay['binning'], 'binning'))
            names = block.pop('preset', [])
            if isinstance(names, str):
                names = [names]
            if not isinstance(names, list):
                raise ConfigError('binning.preset must be a name or list of names')
            bins, bin_origins = {}, {}
            for name in names:
                preset, preset_origins = self._preset(name)
                merge(bins, preset, bin_origins, preset_origins)
            aliases = {'centrality': 'cen_bins', 'pt_by_centrality': 'pt_bins_by_centrality',
                       'ct_by_pt': 'ct_bins_by_pt', 'ct_by_rad': 'ct_bins_by_rad', 'rad': 'rad_bins'}
            aliases['ct'] = 'ct_bins_single' if self.mode == 'ct_single' else None
            aliases['pt'] = 'pt_bins_single' if self.mode == 'pt_single' else (
                'pt_bins' if self.mode == 'pt_ct' else None)
            for key, value in block.items():
                mapped = aliases.get(key, key)
                if mapped not in BIN_KEYS:
                    raise ConfigError(f'unsupported binning.{key} in {self.mode}; use explicit per-outer-bin arrays')
                bins[mapped] = value
                bin_origins.update(_rebased(incoming, ('binning', key), (mapped,), value, source))
            nested = {'common': {'binning': bins}}
            merge(result, nested, out_origins,
                  _rebased(bin_origins, (), ('common', 'binning'), bins, source))
        return result, out_origins

    def apply(self, name, priority, overlay, incoming, source, period=None, allow_compat=False):
        normalised, mapped = self.normalise(overlay, incoming, source, allow_compat=allow_compat)
        if priority in {10, 15, 20, 25, 35, 38}:
            selectors = {('execution', key) for key in
                         ('combine_period', 'training_mode', 'wp_mode', 'analysis_mode')}
            selectors |= {('common', 'tags', 'period'), ('common', 'periods')}
            if any(pointer in selectors for pointer, _ in leaf_values(normalised)):
                raise ConfigError('layers cannot change run selectors; use run.mode/periods/stages')
        dataset = normalised.pop('__dataset__', None)
        if self.combined and period is not None:
            for pointer, _ in leaf_values(normalised):
                allowed = any(pointer[:5] == ('preprocess', 'bdt', key, 'periods', period)
                              for key in ('calibrated_tpc_nsigma', 'calibrated_its_nsigma'))
                if pointer and not allowed:
                    raise ConfigError(f'merged period-specific {".".join(pointer)} is unsupported; '
                                      'unified training/binning/cuts require a global setting or separate runs')
        if dataset is not None:
            selected = period or (self.periods[0] if len(self.periods) == 1 else None)
            if selected is None or selected not in self.catalog:
                raise ConfigError('dataset changes require one selected period or a period-matched override')
            if set(dataset) - DATA_KEYS:
                raise ConfigError(f'unsupported dataset fields: {sorted(set(dataset) - DATA_KEYS)}')
            self.catalog[selected].update(dataset)
            for key, value in dataset.items():
                self.catalog_origins.update(_rebased(mapped, ('__dataset__', key),
                                                    ('datasets', selected, key), value, source))
            self._route_datasets(force=True)
        merge(self.data, normalised, self.origins, mapped)
        fields = ['.'.join(map(str, p)) for p, _ in leaf_values(normalised) if p]
        if dataset is not None:
            fields.extend(f'datasets.{period or self.periods[0]}.{key}' for key in dataset)
        self.trace.append({'name': name, 'priority': priority, 'source': str(source),
                           'period': period, 'fields': fields})
        return normalised

    def _route_datasets(self, force=False):
        common = self.data.setdefault('common', {})
        if 'periods' not in common or 'periods' in self.run or force:
            tags = self.periods if 'periods' in self.run else list(self.catalog)
            if tags and all(tag in self.catalog for tag in tags):
                common['periods'] = []
                for index, tag in enumerate(tags):
                    record = {'tag': tag, **copy.deepcopy(self.catalog[tag])}
                    common['periods'].append(record)
                    self.origins.update(_rebased(self.catalog_origins, ('datasets', tag),
                                                ('common', 'periods', index), record, self.source))
        paths = common.setdefault('path', {})
        selected = self.periods[0] if len(self.periods) == 1 and self.periods[0] in self.catalog else next(iter(self.catalog), None)
        if selected is not None:
            for key, value in self.catalog[selected].items():
                if force or key not in paths or ('periods' in self.run and not self.combined):
                    paths[key] = copy.deepcopy(value)
                    self.origins.update(_rebased(self.catalog_origins, ('datasets', selected, key),
                                                ('common', 'path', key), value, self.source))

    def _run_switches(self):
        if not self.run:
            return
        execution = self.data.setdefault('execution', {})
        if 'periods' in self.run:
            execution['combine_period'] = self.combined
            self.data.setdefault('common', {}).setdefault('tags', {})['period'] = '_'.join(self.periods)
        if 'mode' in self.run:
            upstream = 'bdt_spectrum' if self.mode == 'topology_spectrum' else self.mode
            execution.update(training_mode=upstream, wp_mode=upstream, analysis_mode=self.mode)
        stages = require_object(self.run.get('stages', {}), 'run.stages')
        if set(stages) - {'train', 'wp', 'analysis'}:
            raise ConfigError('run.stages supports train, wp and analysis only')
        for key, value in stages.items():
            execution[{'train': 'training_mode', 'wp': 'wp_mode', 'analysis': 'analysis_mode'}[key]] = mode_name(value)
        selection = self.data.setdefault('analysis', {}).setdefault('selection', {})
        if 'matter' in self.run:
            if self.run['matter'] not in {'both', 'matter', 'antimatter'}:
                raise ConfigError('run.matter must be both, matter or antimatter')
            selection['is_matter'] = self.run['matter']
        for key, target in [('systematics', 'do_systematics'), ('save_pdf', 'save_results_to_pdf'),
                            ('mc_closure_test', 'mc_closure_test')]:
            if key in self.run:
                execution[target] = require_bool(self.run[key], f'run.{key}')
        if 'split_matter_antimatter' in self.run:
            selection['use_split_matter_antimatter'] = require_bool(
                self.run['split_matter_antimatter'], 'run.split_matter_antimatter')
        sources = {'periods': [('execution', 'combine_period'), ('common', 'tags', 'period')],
                   'mode': [('execution', key) for key in ('training_mode', 'wp_mode', 'analysis_mode')],
                   'matter': [('analysis', 'selection', 'is_matter')],
                   'systematics': [('execution', 'do_systematics')],
                   'save_pdf': [('execution', 'save_results_to_pdf')],
                   'mc_closure_test': [('execution', 'mc_closure_test')],
                   'split_matter_antimatter': [('analysis', 'selection', 'use_split_matter_antimatter')]}
        for key, pointers in sources.items():
            if key in self.run:
                for pointer in pointers:
                    self.origins[pointer] = self.origins.get(('run', key), self.source)
        for key in stages:
            pointer = ('execution', {'train': 'training_mode', 'wp': 'wp_mode', 'analysis': 'analysis_mode'}[key])
            self.origins[pointer] = self.origins.get(('run', 'stages', key), self.source)

    def _run_context(self):
        if not self.run:
            return
        self._run_switches()
        self._route_datasets()
        # Paths are identifiers, not performance-label strings. Isolation may
        # relocate them again without changing the effective physics settings.
        name = self.run.get('name', '')
        if not isinstance(name, str) or (name and (not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name in {'.', '..'})):
            raise ConfigError('run.name must be a safe single directory identifier')
        ids = '_'.join(self.periods) or 'default'
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', ids):
            raise ConfigError('selected dataset tags must be safe directory identifiers')
        matter = self.data['analysis']['selection'].get('is_matter', 'both')
        prefix = '${H3L_WORK_ROOT}' + ('/' + name if name else '')
        paths = self.data['common']['path']
        paths.update(snapshot_dir=f'{prefix}/SnapShotsData/{self.mode}/{matter}/{ids}',
                     model_dir=f'{prefix}/MLProcess/{self.mode}/{matter}/{ids}/TrainedModels',
                     wp_dir=f'{prefix}/MLProcess/{self.mode}/{matter}/{ids}/WorkingPoint',
                     qa_dir=f'{prefix}/MLProcess/{self.mode}/{matter}/{ids}/QAPlots',
                     output_dir=f'{prefix}/Outputs')
        for key in ('snapshot_dir', 'model_dir', 'wp_dir', 'qa_dir', 'output_dir'):
            self.origins[('common', 'path', key)] = self.origins.get(('run',), self.source)
        self.trace.append({'name': 'run context', 'priority': 40, 'source': str(self.origins.get(('run',), self.source)),
                           'fields': ['execution', 'analysis.selection', 'common.tags.period', 'common.path']})

    def _selection(self):
        block = self.data.pop('__selection__', None)
        if block is None:
            return
        allowed = {'basic', 'pt', 'radius', 'its_nsigma', 'mc_require_two_body',
                   'mc_denominator_outer_cut', 'dynamic_its_cluster_selection'}
        if set(block) - allowed:
            raise ConfigError(f'unknown selection fields: {sorted(set(block) - allowed)}')
        destination = self.data.setdefault('common', {}).setdefault('selection', {})
        inherited = destination.get('basic_selection_data', '')
        basic = block.get('basic', inherited)
        if not isinstance(basic, str):
            raise ConfigError('selection.basic must be a C++ expression string')
        variables = {'pt': 'fPt', 'radius': 'fDecRad', 'its_nsigma': 'fNSigmaITSHe3'}
        if 'basic' not in block:
            for key, variable in variables.items():
                if key in block and re.search(r'\b' + variable + r'\b', inherited):
                    raise ConfigError(f'selection.{key} overlaps the inherited basic expression; '
                                      'set selection.basic explicitly rather than rewriting C++ cuts implicitly')
        terms = []
        if basic:
            terms.append(f'({basic})' if any(k in block for k in variables) else basic)
        for name, variable in [('pt', 'fPt'), ('radius', 'fDecRad')]:
            if name not in block or block[name] is None:
                continue
            bounds = block[name]
            if isinstance(bounds, list) and len(bounds) == 2:
                bounds = {'min': bounds[0], 'max': bounds[1]}
            require_object(bounds, f'selection.{name}')
            if not bounds or set(bounds) - {'min', 'max'}:
                raise ConfigError(f'selection.{name} requires min/max bounds')
            for key, value in bounds.items():
                if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value):
                    raise ConfigError(f'selection.{name}.{key} must be finite numeric')
            if 'min' in bounds and 'max' in bounds and bounds['min'] >= bounds['max']:
                raise ConfigError(f'selection.{name} bounds must increase')
            for key, operator in [('min', '>'), ('max', '<')]:
                if key in bounds:
                    terms.append(f'{variable} {operator} {bounds[key]:g}')
        if block.get('its_nsigma') is not None:
            value = block['its_nsigma']
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
                raise ConfigError('selection.its_nsigma must be a positive finite number')
            terms.append(f'TMath::Abs(fNSigmaITSHe3) < {float(value)}')
        destination['basic_selection_data'] = ' && '.join(terms)
        for key, canonical in [('mc_require_two_body', 'mc_acceptance_require_two_body'),
                               ('mc_denominator_outer_cut', 'mc_acceptance_outer_bin_cut_denominator'),
                               ('dynamic_its_cluster_selection', 'dynamic_its_cluster_selection')]:
            if key in block:
                destination[canonical] = (require_bool(block[key], f'selection.{key}')
                                          if key != 'dynamic_its_cluster_selection' else block[key])
                self.origins.update(_rebased(self.origins, ('__selection__', key),
                                            ('common', 'selection', canonical), block[key], self.source))
        used = [self.origins.get(('__selection__', key), self.source) for key in block]
        self.origins[('common', 'selection', 'basic_selection_data')] = used[-1] if used else self.source

    def _fit_templates(self):
        def expanded(spec, prefix, active=()):
            require_object(spec, '.'.join(prefix))
            explicit = {k: copy.deepcopy(v) for k, v in spec.items() if k != 'template'}
            local = _rebased(self.origins, prefix, (), explicit, self.source)
            if 'template' not in spec:
                return explicit, local
            name = spec['template']
            if not isinstance(name, str) or name not in self.templates:
                raise ConfigError(f'unknown fit parameter template {name!r}')
            if name in active:
                raise ConfigError('fit parameter template cycle')
            inherited, inherited_origins = expanded(self.templates[name], ('fit_parameter_templates', name), (*active, name))
            merge(inherited, explicit, inherited_origins, local)
            return inherited, inherited_origins

        def expand(spec, prefix):
            if not isinstance(spec, dict) or 'template' not in spec:
                return
            value, local = expanded(spec, prefix)
            spec.clear()
            spec.update(value)
            for old in list(self.origins):
                if old[:len(prefix)] == prefix:
                    del self.origins[old]
            self.origins.update(_rebased(local, (), prefix, value, self.source))
        for section in ('fit', 'systematics'):
            node = self.data.get('analysis', {}).get(section, {})
            for name, spec in node.get('integral_fit_parameters', {}).items():
                expand(spec, ('analysis', section, 'integral_fit_parameters', name))
            for centrality, functions in node.get('integral_fit_parameters_by_centrality', {}).items():
                for name, spec in functions.items():
                    expand(spec, ('analysis', section, 'integral_fit_parameters_by_centrality', centrality, name))

    def compile(self, explicit):
        compat = self.compatibility
        if any(p not in INEFFECTIVE for p, _ in leaf_values(compat) if p):
            raise ConfigError('compatibility may contain ineffective legacy serialization fields only')
        base = self.data
        self.data = copy.deepcopy(compat)
        self.origins.update(_rebased(self.origins, ('compatibility',), (), compat, self.source))
        self.apply('shared defaults', 0, base, self.origins, self.source, allow_compat=True)
        self._route_datasets()
        self._run_context()
        candidates = []
        if self.run:
            modes = self.mode_defaults
            for key in modes:
                mode_name(key)
            if self.mode in modes:
                prefix = ('mode_defaults', self.mode)
                candidates.append((10, 'mode defaults', modes[self.mode], prefix, None, False))
            periods = self.period_defaults
            if set(periods) - set(self.catalog):
                raise ConfigError(f'unknown period_defaults tags: {sorted(set(periods) - set(self.catalog))}')
            for period in self.periods:
                if period in periods:
                    candidates.append((20, f'period defaults {period}', periods[period],
                                       ('period_defaults', period), period, False))
        rules = [] if self.meta['overrides'] is None else self.meta['overrides']
        if not isinstance(rules, list):
            raise ConfigError('overrides must be a list')
        for index, rule in enumerate(rules):
            require_object(rule, f'overrides[{index}]')
            if set(rule) - {'name', 'enable', 'match', 'set'}:
                raise ConfigError(f'unknown override fields at index {index}')
            require_bool(rule.get('enable', True), f'overrides[{index}].enable')
            match = require_object(rule.get('match', {}), f'overrides[{index}].match')
            if not match or set(match) - {'period', 'mode'}:
                raise ConfigError('override match supports period and mode only')
            require_object(rule.get('set'), f'overrides[{index}].set')
            selected_modes = match.get('mode', [self.mode])
            selected_modes = [selected_modes] if isinstance(selected_modes, str) else selected_modes
            if not isinstance(selected_modes, list) or not selected_modes:
                raise ConfigError('match.mode must be a mode or nonempty list')
            selected_modes = [mode_name(x) for x in selected_modes]
            selected_periods = match.get('period', self.periods)
            selected_periods = [selected_periods] if isinstance(selected_periods, str) else selected_periods
            if not isinstance(selected_periods, list) or not selected_periods or any(not isinstance(x, str) for x in selected_periods):
                raise ConfigError('match.period must be a tag or nonempty list')
            unknown = set(selected_periods) - set(self.catalog) - set(self.periods)
            if unknown:
                raise ConfigError(f'unknown override periods: {sorted(unknown)}')
            if not rule.get('enable', True) or self.mode not in selected_modes:
                continue
            period_matched = [x for x in self.periods if x in selected_periods]
            if 'period' not in match:
                period_matched = [None]
            rank = 35 if 'period' in match and 'mode' in match else (25 if 'period' in match else 15)
            for period in period_matched:
                candidates.append((rank, rule.get('name', f'override {index}'), rule['set'],
                                   ('overrides', index, 'set'), period, True))
        written = {}
        for rank, name, overlay, prefix, period, is_rule in sorted(candidates, key=lambda x: x[0]):
            source = self.origins.get(prefix, self.source)
            incoming = _rebased(self.origins, prefix, (), overlay, source)
            if is_rule:
                normalised, _ = self.normalise(overlay, incoming, source)
                for pointer, value in leaf_values(normalised):
                    scope = period if pointer[:1] == ('__dataset__',) else None
                    key = (rank, scope, pointer)
                    if key in written and written[key][0] != value:
                        raise ConfigError(f'same-priority override conflict for {".".join(pointer)}: '
                                          f'{written[key][1]} versus {name}')
                    written[key] = (value, name)
            self.apply(name, rank, overlay, incoming, source, period)
        if 'preset' in self.run:
            name = self.run['preset']
            if not isinstance(name, str) or name not in self.run_presets:
                raise ConfigError(f'unknown run preset {name!r}')
            block = require_object(self.run_presets[name], f'run_presets.{name}')
            if set(block) != {'mode', 'settings'} or mode_name(block['mode']) != self.mode:
                raise ConfigError(f'run preset {name!r} must declare the selected mode and settings')
            overlay = require_object(block['settings'], f'run_presets.{name}.settings')
            prefix = ('run_presets', name, 'settings')
            incoming = _rebased(self.origins, prefix, (), overlay, self.source)
            self.apply(f'run preset: {name}', 38, overlay, incoming, self.source)
        for index, (overlay, incoming) in enumerate(explicit):
            clean = {key: value for key, value in overlay.items() if key not in META | {'profiles', 'runtime', 'extends', 'include'}}
            if clean:
                self.apply('run file' if index == 0 else 'CLI profile', 40 + index,
                           clean, incoming, self.source)
        self._selection()
        self._fit_templates()
        # Explicit run switches have the highest priority. Do not reroute cache
        # paths here: a user may have explicitly overridden a path in the run file.
        self._run_switches()
        if 'periods' in self.run and [p['tag'] for p in self.data['common']['periods']] != self.periods:
            raise ConfigError('common.periods conflicts with run.periods; use datasets or dataset overrides')
        return self.data, self.origins, self.trace, self.warnings


def compile_layers(data, origins, source, explicit):
    version = data.get('config_version')
    controls = set(data) & (META | MODULES | {'dataset'})
    if version is None and not controls:
        return data, origins, [], []
    if type(version) is not int or version != 2:
        raise ConfigError('layered configuration requires config_version: 2')
    return Layers(data, origins, source).compile(explicit)
