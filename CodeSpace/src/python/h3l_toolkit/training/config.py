"""Training configuration resolution, overrides and bin matching."""


from pathlib import Path

from .selection import build_dynamic_its_selection_expr, join_selection_parts


def sanitize_period_tag(tag):
    return ''.join(c if c.isalnum() or c in ('_', '-') else '_' for c in str(tag))


def combined_period_tag(periods):
    tags = []
    for iper, period in enumerate(periods):
        if isinstance(period, dict):
            tag = period.get('tag', f'period{iper}')
        else:
            tag = f'period{iper}'
        tags.append(sanitize_period_tag(tag))
    return '_'.join([t for t in tags if t]) or 'combined_period'


def combined_top_dir(path_value, tag, flat=False):
    if flat:
        return str(Path(path_value))
    path = Path(path_value)
    return str(path.parent / tag)


def combined_sub_dir(path_value, tag, flat=False):
    if flat:
        return str(Path(path_value))
    path = Path(path_value)
    return str(path.parent.parent / tag / path.name)


def normalize_mix_mode(mode_raw, default_mode='pt_ct'):
    if isinstance(mode_raw, bool):
        mode_raw = 'pt_ct' if mode_raw else 'pt_ct_single'
    mode = str(mode_raw if mode_raw is not None else default_mode).strip().lower().replace('-', '_')
    aliases = {
        'ptct': 'pt_ct',
        'radct': 'rad_ct',
        'decayradiusct': 'rad_ct',
        'decay_radius_ct': 'rad_ct',
        'cenpt': 'cen_pt',
        'ptctsingle': 'pt_ct_single',
        'ptsingle': 'pt_single',
        'ctsingle': 'ct_single',
    }
    return aliases.get(mode, mode)


def format_bin_edge(value):
    return f"{float(value):g}"


def normalize_is_matter(value):
    text = str(value if value is not None else 'both').strip().lower().replace('-', '_')
    if text in ('matter', 'm'):
        return 'matter'
    if text in ('antimatter', 'anti_matter', 'anti', 'a'):
        return 'antimatter'
    return 'both'


def matter_suffix(is_matter, enabled=True):
    if not enabled:
        return ''
    tag = normalize_is_matter(is_matter)
    return f"_{tag}" if tag in ('matter', 'antimatter') else ''


def resolve_bdt_config(raw_config):
    if not isinstance(raw_config, dict):
        raise ValueError('Configuration root must be a mapping object.')

    preprocess = raw_config.get('preprocess', None)
    if not isinstance(preprocess, dict) or not isinstance(preprocess.get('bdt', None), dict):
        return raw_config

    cfg = dict(preprocess['bdt'])
    common = raw_config.get('common', {}) if isinstance(raw_config.get('common', {}), dict) else {}
    analysis = raw_config.get('analysis', {}) if isinstance(raw_config.get('analysis', {}), dict) else {}
    execution = raw_config.get('execution', {}) if isinstance(raw_config.get('execution', {}), dict) else {}
    paths = common.get('path', {}) if isinstance(common.get('path', {}), dict) else {}
    binning = common.get('binning', {}) if isinstance(common.get('binning', {}), dict) else {}
    selection = common.get('selection', {}) if isinstance(common.get('selection', {}), dict) else {}
    tree_names = common.get('tree_names', {}) if isinstance(common.get('tree_names', {}), dict) else {}
    tags = common.get('tags', {}) if isinstance(common.get('tags', {}), dict) else {}
    periods = common.get('periods', []) if isinstance(common.get('periods', []), list) else []
    combine_period = bool(execution.get('combine_period', False))
    if combine_period and not periods:
        raise ValueError('execution.combine_period=true requires non-empty common.periods.')
    if combine_period:
        for iper, period in enumerate(periods):
            if not isinstance(period, dict):
                raise ValueError(f'common.periods[{iper}] must be a mapping object.')
            for key in ('data_path', 'mc_path'):
                if not period.get(key):
                    raise ValueError(f'common.periods[{iper}].{key} is required in combined-period mode.')
    cfg['period_tag'] = str(tags.get('period', cfg.get('period_tag', ''))).strip()
    cfg['mc_closure_test'] = bool(execution.get('mc_closure_test', cfg.get('mc_closure_test', False)))
    cfg['mc_closure_use_generated_binning'] = bool(
        execution.get('mc_closure_use_generated_binning',
                      cfg.get('mc_closure_use_generated_binning', False))
    )

    path_map = {
        'data_path': ['data_path'],
        'mc_path': ['mc_path'],
        'snapshot_dir': ['snapshot_dir'],
        'model_dir': ['model_dir'],
        'QA_dir': ['qa_dir'],
        'WP_dir': ['wp_dir'],
    }
    for target, keys in path_map.items():
        if target in cfg:
            continue
        for key in keys:
            val = paths.get(key, None)
            if val not in (None, ''):
                cfg[target] = val
                break

    if 'tree_name_data' not in cfg and tree_names.get('data', None):
        cfg['tree_name_data'] = tree_names['data']
    if 'tree_name_mc' not in cfg and tree_names.get('mc', None):
        cfg['tree_name_mc'] = tree_names['mc']
    if combine_period and periods and 'periods' not in cfg:
        cfg['periods'] = periods
    if combine_period and periods:
        tag = combined_period_tag(periods)
        flat_combined_output = bool(execution.get('flat_combined_output', False))
        cfg['combined_period_tag'] = tag
        if cfg.get('snapshot_dir'):
            cfg['snapshot_dir'] = combined_top_dir(cfg['snapshot_dir'], tag, flat_combined_output)
        for key in ('model_dir', 'QA_dir', 'WP_dir'):
            if cfg.get(key):
                cfg[key] = combined_sub_dir(cfg[key], tag, flat_combined_output)

    if 'mix_mode' not in cfg and isinstance(execution, dict):
        training_mode = execution.get('training_mode', None)
        if training_mode is not None:
            cfg['mix_mode'] = training_mode
    mix_mode = normalize_mix_mode(cfg.get('mix_mode', None), 'pt_ct')

    mode_profiles = analysis.get('mode_profiles', {}) if isinstance(analysis.get('mode_profiles', {}), dict) else {}
    mode_profile = mode_profiles.get(mix_mode, {}) if isinstance(mode_profiles.get(mix_mode, {}), dict) else {}
    analysis_selection = analysis.get('selection', {}) if isinstance(analysis.get('selection', {}), dict) else {}
    cfg['is_matter'] = normalize_is_matter(analysis_selection.get('is_matter', cfg.get('is_matter', 'both')))
    cfg['use_split_matter_antimatter'] = bool(
        cfg.get('use_split_matter_antimatter',
                analysis_selection.get('use_split_matter_antimatter',
                                       analysis.get('use_split_matter_antimatter', False)))
    )
    basic_sel = cfg.get('basic_selection_data', None)
    if not basic_sel:
        basic_sel = selection.get('basic_selection_data', None)
    dynamic_its_selection = build_dynamic_its_selection_expr(selection)
    cfg['dynamic_its_cluster_selection'] = dynamic_its_selection
    cfg['basic_selection_data'] = join_selection_parts(
        basic_sel,
        dynamic_its_selection,
        analysis_selection.get('additional_data_selection_general', None),
        mode_profile.get('additional_data_selection', None),
    )

    for key in ['cen_bins', 'pt_bins_by_centrality', 'pt_bins', 'rad_bins', 'ct_bins_single', 'pt_bins_single']:
        if key not in cfg and key in binning:
            cfg[key] = binning[key]
    if 'ct_bins' not in cfg and 'ct_bins_by_pt' in binning:
        cfg['ct_bins'] = binning['ct_bins_by_pt']
    if 'ct_bins_by_rad' not in cfg and 'ct_bins_by_rad' in binning:
        cfg['ct_bins_by_rad'] = binning['ct_bins_by_rad']
    return cfg


class TrainingConfigMixin:
    @staticmethod
    def _unique_columns(columns):
        out = []
        seen = set()
        for col in columns:
            if col in seen:
                continue
            seen.add(col)
            out.append(col)
        return out

    def _all_configured_training_variables(self):
        variables = list(self.training_variables)
        if self.use_training_overrides:
            for override in self.training_overrides:
                if not isinstance(override, dict):
                    continue
                if not self._override_enabled(override):
                    continue
                override_vars = override.get('training_variables', None)
                if isinstance(override_vars, list):
                    variables.extend(override_vars)
        return self._unique_columns(variables)

    @staticmethod
    def _override_enabled(override):
        if not isinstance(override, dict):
            return False
        return bool(override.get('enable', override.get('enabled', True)))

    @staticmethod
    def _normalise_override_modes(raw_modes):
        if raw_modes in (None, '', []):
            return []
        if isinstance(raw_modes, str):
            raw_modes = [raw_modes]
        if not isinstance(raw_modes, list):
            return []
        return [normalize_mix_mode(mode) for mode in raw_modes]

    @staticmethod
    def _normalise_override_bins(override):
        if not isinstance(override, dict):
            return []
        bins = override.get('bins', None)
        if bins is None:
            bins = []
            for key in ('cen_pt', 'pt_ct', 'rad_ct', 'ct_single', 'pt_single', 'pt_ct_single'):
                if key in override and isinstance(override[key], dict):
                    bins.append({'type': key, **override[key]})
            legacy = {}
            if 'centrality_ranges' in override or 'cen_ranges' in override:
                legacy['centrality_ranges'] = override.get('centrality_ranges', override.get('cen_ranges', []))
            if 'pt_ranges' in override or 'pt_bins' in override:
                legacy['pt_ranges'] = override.get('pt_ranges', override.get('pt_bins', []))
            if 'rad_ranges' in override or 'rad_bins' in override:
                legacy['rad_ranges'] = override.get('rad_ranges', override.get('rad_bins', []))
            if 'ct_ranges' in override or 'ct_bins' in override:
                legacy['ct_ranges'] = override.get('ct_ranges', override.get('ct_bins', []))
            if legacy:
                legacy['type'] = override.get('type', override.get('binning', None))
                bins.append(legacy)
        if isinstance(bins, dict):
            bins = [bins]
        if not isinstance(bins, list):
            return []
        return [bin_cfg for bin_cfg in bins if isinstance(bin_cfg, dict)]

    @staticmethod
    def _range_matches(configured_ranges, actual_range):
        if configured_ranges is None:
            return True
        if actual_range is None or None in actual_range:
            return False
        if not isinstance(configured_ranges, list):
            return False
        actual_min, actual_max = float(actual_range[0]), float(actual_range[1])
        for rng in configured_ranges:
            if not isinstance(rng, (list, tuple)) or len(rng) != 2:
                continue
            lo, hi = float(rng[0]), float(rng[1])
            if abs(actual_min - lo) < 1e-6 and abs(actual_max - hi) < 1e-6:
                return True
        return False

    @staticmethod
    def _bin_type_compatible(bin_type, mix_mode):
        if bin_type in (None, '', 'any', 'all'):
            return True
        return normalize_mix_mode(bin_type) == normalize_mix_mode(mix_mode)

    def _override_matches(self, override, cen_range=None, pt_range=None, ct_range=None, rad_range=None):
        if not isinstance(override, dict):
            return False
        if not self._override_enabled(override):
            return False
        modes = self._normalise_override_modes(override.get('modes', override.get('mode', None)))
        if modes and normalize_mix_mode(self.mix_mode) not in modes:
            return False

        bins = self._normalise_override_bins(override)
        if not bins:
            return True

        for bin_cfg in bins:
            if not self._bin_type_compatible(bin_cfg.get('type', bin_cfg.get('binning', None)), self.mix_mode):
                continue
            cen_ranges = bin_cfg.get('centrality_ranges', bin_cfg.get('cen_ranges', None))
            pt_ranges = bin_cfg.get('pt_ranges', bin_cfg.get('pt_bins', None))
            rad_ranges = bin_cfg.get('rad_ranges', bin_cfg.get('rad_bins', None))
            ct_ranges = bin_cfg.get('ct_ranges', bin_cfg.get('ct_bins', None))
            if not self._range_matches(cen_ranges, cen_range):
                continue
            if not self._range_matches(pt_ranges, pt_range):
                continue
            if not self._range_matches(rad_ranges, rad_range):
                continue
            if not self._range_matches(ct_ranges, ct_range):
                continue
            return True
        return False

    def _active_training_config(self, cen_range=None, pt_range=None, ct_range=None, rad_range=None):
        cfg = {
            'name': 'default',
            'training_variables': list(self.training_variables),
            'side_band_edges': list(self.side_band_edges),
            'bkg_fraction_max': self.bkg_fraction_max,
            'hyperparams': dict(self.hyperparams),
            'test_set_size': self.test_set_size,
            'efficiency_min': self.efficiency_min,
            'efficiency_max': self.efficiency_max,
            'npoints_for_effi': self.npoints_for_effi,
            'score_efficiency_max_retrain_attempts': self.score_efficiency_max_retrain_attempts,
            'mc_use_full_centrality': False,
            'mc_centrality_range': None,
            'use_optuna': self.use_optuna,
            'optuna': dict(self.optuna_config),
        }
        if self.use_training_overrides:
            for override in self.training_overrides:
                if not self._override_matches(override, cen_range, pt_range, ct_range, rad_range):
                    continue
                cfg['name'] = override.get('name', cfg['name'])
                if isinstance(override.get('training_variables', None), list):
                    cfg['training_variables'] = list(override['training_variables'])
                if isinstance(override.get('side_band_edges', None), list) and len(override['side_band_edges']) == 2:
                    cfg['side_band_edges'] = list(override['side_band_edges'])
                if 'bkg_fraction_max' in override:
                    cfg['bkg_fraction_max'] = override['bkg_fraction_max']
                if isinstance(override.get('hyperparams', None), dict):
                    merged = dict(cfg['hyperparams'])
                    merged.update(override['hyperparams'])
                    cfg['hyperparams'] = merged
                for key in ('test_set_size', 'efficiency_min', 'efficiency_max', 'npoints_for_effi', 'score_efficiency_max_retrain_attempts', 'use_optuna'):
                    if key in override:
                        cfg[key] = override[key]
                if isinstance(override.get('optuna', None), dict):
                    merged_optuna = dict(cfg.get('optuna', {}))
                    merged_optuna.update(override['optuna'])
                    cfg['optuna'] = merged_optuna
                if 'mc_use_full_centrality' in override:
                    cfg['mc_use_full_centrality'] = bool(override['mc_use_full_centrality'])
                if isinstance(override.get('mc_centrality_range', None), list) and len(override['mc_centrality_range']) == 2:
                    cfg['mc_centrality_range'] = list(override['mc_centrality_range'])
                break
        cfg['npoints_for_effi'] = int(cfg['npoints_for_effi'])
        cfg['efficiency_min'] = float(cfg['efficiency_min'])
        cfg['efficiency_max'] = float(cfg['efficiency_max'])
        cfg['test_set_size'] = float(cfg['test_set_size'])
        cfg['score_efficiency_max_retrain_attempts'] = max(1, int(cfg['score_efficiency_max_retrain_attempts']))
        cfg['use_optuna'] = bool(cfg.get('use_optuna', False))
        return cfg

    def _ensure_range(self, rng, name):
        if rng is None:
            raise ValueError(f"{name} range is required for this mode.")
        if len(rng) != 2:
            raise ValueError(f"{name} range must have exactly two values.")
        return rng[0], rng[1]
