"""Training setup, per-bin execution and ordered mode dispatch."""


from pathlib import Path

from .calibration import CalibrationMixin
from .config import TrainingConfigMixin, format_bin_edge, matter_suffix, normalize_is_matter, normalize_mix_mode
from .fitting import FittingMixin
from .optimization import OptimizationMixin
from .qa import TrainingQAMixin
from .selection import SelectionMixin
from .snapshots import SnapshotMixin


class BDTPreProcess(TrainingConfigMixin, CalibrationMixin, SelectionMixin, SnapshotMixin, OptimizationMixin, FittingMixin, TrainingQAMixin):
    def __init__(self, config):
        # 配置项
        self.data_path = config['data_path']
        self.mc_path = config['mc_path']
        self.period_tag = str(config.get('period_tag', '')).strip() or None
        self.periods = config.get('periods', [])
        self.period_weight_mode = str(config.get('period_weight_mode', 'none')).strip().lower()
        self.mc_closure_test = bool(config.get('mc_closure_test', False))
        self.mc_closure_use_generated_binning = bool(config.get('mc_closure_use_generated_binning', False))
        self.dynamic_its_cluster_selection = config.get('dynamic_its_cluster_selection', None)
        self.is_matter = normalize_is_matter(config.get('is_matter', 'both'))
        self.use_split_matter_antimatter = bool(config.get('use_split_matter_antimatter', False))
        self.matter_suffix = matter_suffix(self.is_matter, self.use_split_matter_antimatter)
        self.use_training_overrides = bool(config.get('use_training_overrides', False))
        self.training_overrides = config.get('training_overrides', [])
        if not isinstance(self.training_overrides, list):
            self.training_overrides = []
        self.mc_pt_bin_var = str(config.get('mc_pt_bin_var', 'fPt')).strip() or 'fPt'
        self.tree_name_data = config['tree_name_data']
        self.tree_name_mc = config['tree_name_mc']
        self.pt_bins = config.get('pt_bins', None)
        self.rad_bins = config.get('rad_bins', None)
        self.ct_bins = config.get('ct_bins', None)
        self.ct_bins_by_rad = config.get('ct_bins_by_rad', None)
        self.pt_bins_single = config.get('pt_bins_single', None)
        self.ct_bins_single = config.get('ct_bins_single', None)
        self.pt_bin = config.get('pt_bin', None)   # for separate mode optional
        self.ct_bin = config.get('ct_bin', None)   # for separate mode optional
        self.basic_selection_data = config.get('basic_selection_data', None)
        self.training_variables = config['training_variables']
        self.extra_vars_save_data = config.get('extra_vars_save_data', [])
        self.extra_vars_save_mc = config.get('extra_vars_save_mc', [])
        self.test_set_size = config['test_set_size']
        self.bkg_fraction_max = config['bkg_fraction_max']
        self.random_state = config['random_state']
        self.hyperparams = config['hyperparams']
        self.use_calibrated_tpc_nsigma = bool(config.get('use_calibrated_tpc_nsigma', False))
        self.calibrated_tpc_nsigma = config.get('calibrated_tpc_nsigma', {})
        if not isinstance(self.calibrated_tpc_nsigma, dict):
            self.calibrated_tpc_nsigma = {}
        self.use_calibrated_its_nsigma = bool(config.get('use_calibrated_its_nsigma', False))
        self.calibrated_its_nsigma = config.get('calibrated_its_nsigma', {})
        if not isinstance(self.calibrated_its_nsigma, dict):
            self.calibrated_its_nsigma = {}
        self.use_optuna = bool(config.get('use_optuna', False))
        self.optuna_config = config.get('optuna', {})
        if not isinstance(self.optuna_config, dict):
            self.optuna_config = {}
        self.npoints_for_effi = int(config['npoints_for_effi'])
        eff_range = config.get('efficiency_range', None)
        if eff_range is not None:
            if not isinstance(eff_range, (list, tuple)) or len(eff_range) != 2:
                raise ValueError("efficiency_range must be a two-element list: [min, max].")
            self.efficiency_min = float(eff_range[0])
            self.efficiency_max = float(eff_range[1])
        else:
            self.efficiency_min = float(config.get('efficiency_min', 0.5))
            self.efficiency_max = float(config.get('efficiency_max', 0.99))
        if self.npoints_for_effi < 2:
            raise ValueError("npoints_for_effi must be >= 2.")
        if not (0.0 < self.efficiency_min < self.efficiency_max <= 1.0):
            raise ValueError(
                f"Invalid BDT efficiency range: min={self.efficiency_min}, max={self.efficiency_max}. "
                "Require 0 < min < max <= 1."
            )
        self.make_training_qa = bool(config.get('make_training_qa', True))
        self.qa_plot_bins = int(config.get('qa_plot_bins', 100))
        self.skip_existing_training_outputs = bool(config.get('skip_existing_training_outputs', False))
        self.score_efficiency_max_retrain_attempts = int(config.get('score_efficiency_max_retrain_attempts', 5))
        if self.score_efficiency_max_retrain_attempts < 1:
            self.score_efficiency_max_retrain_attempts = 1
        self.side_band_edges = config.get('side_band_edges', [2.95, 3.02])
        self.cen_bins = config.get('cen_bins', None)
        self.pt_bins_by_centrality = config.get('pt_bins_by_centrality', None)
        self.target_cen_ranges = config.get('target_cen_ranges', config.get('target_centrality_ranges', []))
        self.target_pt_ranges = config.get('target_pt_ranges', config.get('target_pt_range', []))
        self.target_rad_ranges = config.get('target_rad_ranges', config.get('target_rad_range', []))
        self.target_ct_ranges = config.get('target_ct_ranges', config.get('target_ct_range', []))
        self.snapshot_dir = Path(config.get('snapshot_dir', 'snapshots'))
        self.models_dir = Path(config.get('model_dir', 'models'))
        self.QA_dir = Path(config.get('QA_dir', 'QAPlots'))
        self.WP_dir = Path(config.get('WP_dir', 'WorkPoints'))
        self.snapshot_dir.mkdir(parents=True, exist_ok=True)
        self.models_dir.mkdir(parents=True, exist_ok=True)
        self.QA_dir.mkdir(parents=True, exist_ok=True)
        self.WP_dir.mkdir(parents=True, exist_ok=True)
        self.training_failures = []
        self.training_unit_count = 0
        self.score_efficiency_files = []
        mix_mode_cfg = config.get('mix_mode', 'pt_ct')
        self.mix_mode = normalize_mix_mode(mix_mode_cfg, 'pt_ct')
        self._declare_its_helpers()

        # prepare ROOT chains and RDataFrames
        self.period_rdfs = []
        self._opened_files = []
        self._chains = []
        if self.periods:
            for iper, period in enumerate(self.periods):
                tag = str(period.get('tag', f'period{iper}'))
                data_path = period.get('data_path', self.data_path)
                mc_path = period.get('mc_path', self.mc_path)
                data_rdf = self._make_ready_rdf(data_path, self.tree_name_data, is_mc=False, period_tag=tag)
                mc_rdf = self._make_ready_rdf(mc_path, self.tree_name_mc, is_mc=True, period_tag=tag)
                if self.basic_selection_data:
                    data_rdf = data_rdf.Filter(self.basic_selection_data)
                    mc_rdf = mc_rdf.Filter(self.basic_selection_data)
                self.period_rdfs.append({'tag': tag, 'data_rdf': data_rdf, 'mc_rdf': mc_rdf})
            print(f"[Info] Multi-period training enabled with {len(self.period_rdfs)} periods, period_weight_mode={self.period_weight_mode}")
        else:
            self.data_rdf = self._make_ready_rdf(
                self.data_path, self.tree_name_data, is_mc=False, period_tag=self.period_tag)
            self.mc_rdf = self._make_ready_rdf(
                self.mc_path, self.tree_name_mc, is_mc=True, period_tag=self.period_tag)
            if self.basic_selection_data:
                self.data_rdf = self.data_rdf.Filter(self.basic_selection_data)
                self.mc_rdf = self.mc_rdf.Filter(self.basic_selection_data) # Ensure to synchronize the basic selection on MC
        if self.extra_vars_save_data:
            self.data_columns = self._unique_columns(self._all_configured_training_variables() + self.extra_vars_save_data)
        else:
            self.data_columns = self._unique_columns(self._all_configured_training_variables() + ["fPt", "fDecRad", "fCt", "fMassH3L", "fIsMatter"])
        if self.mc_closure_test and self.mc_closure_use_generated_binning:
            self.data_columns = self._unique_columns(self.data_columns + ["fGenDecRad", "fGenCt"])
        if self.extra_vars_save_mc:
            self.mc_columns = self._unique_columns(self._all_configured_training_variables() + self.extra_vars_save_mc)
        else:
            self.mc_columns = self._unique_columns(self._all_configured_training_variables() + ["fPt", "fDecRad", "fAbsGenPt", "fGenDecRad", "fGenCt", "fMassH3L", "fIsMatter"])

        if self.use_calibrated_tpc_nsigma:
            print("[Info] Calibrated He3 TPC nSigma is enabled; legacy mean-shift correction is disabled.")
        if self.use_calibrated_its_nsigma:
            print("[Info] Calibrated He3 ITS nSigma is enabled.")
        if self.use_optuna:
            print("[Info] Optuna hyperparameter optimization is enabled.")

    def _make_label(self, pt_range=None, ct_range=None, cen_range=None, rad_range=None):
        parts = []
        if cen_range and None not in cen_range:
            parts.append(f"cen_{format_bin_edge(cen_range[0])}_{format_bin_edge(cen_range[1])}")
        if pt_range and None not in pt_range:
            parts.append(f"pt_{format_bin_edge(pt_range[0])}_{format_bin_edge(pt_range[1])}")
        if rad_range and None not in rad_range:
            parts.append(f"rad_{format_bin_edge(rad_range[0])}_{format_bin_edge(rad_range[1])}")
        if ct_range and None not in ct_range:
            parts.append(f"ct_{format_bin_edge(ct_range[0])}_{format_bin_edge(ct_range[1])}")
        return "_".join(parts) if parts else "all"

    def _make_description(self, pt_range=None, ct_range=None, cen_range=None, rad_range=None):
        parts = []
        if cen_range and None not in cen_range:
            parts.append(f"centrality {cen_range[0]}-{cen_range[1]}")
        if pt_range and None not in pt_range:
            parts.append(f"pT {pt_range[0]}-{pt_range[1]} GeV/c")
        if rad_range and None not in rad_range:
            parts.append(f"DecayRadius {rad_range[0]}-{rad_range[1]} cm")
        if ct_range and None not in ct_range:
            parts.append(f"ct {ct_range[0]}-{ct_range[1]} cm")
        return ", ".join(parts) if parts else "full phase space"

    def _process_training_unit(self, pt_range=None, ct_range=None, cen_range=None, rad_range=None):
        self.training_unit_count += 1
        label = self._make_label(pt_range, ct_range, cen_range, rad_range)
        output_label = f"{label}{self.matter_suffix}"
        pretty_label = self._make_description(pt_range, ct_range, cen_range, rad_range)
        if self.skip_existing_training_outputs and self._has_completed_training_outputs(label):
            score_eff_path = self.WP_dir / f"score_efficiency_array_{output_label}.txt"
            self.score_efficiency_files.append(str(score_eff_path))
            print(f"[SNAPSHOT+ML] Skipping completed training outputs for {pretty_label} ({label})")
            model_hdl = self._load_existing_model_handler(label)
            data_root = self.snapshot_dir / f"data_{output_label}.root"
            if model_hdl is not None:
                if not self._predict_and_rewrite_data_file(data_root, model_hdl, column_name="model_output"):
                    self.training_failures.append(f'Failed to predict cached snapshot for {pretty_label}.')
            else:
                self.training_failures.append(f'Failed to load cached model for {pretty_label}.')
            return
        print(f"[SNAPSHOT+ML] Processing {pretty_label}")
        active_cfg = self._active_training_config(cen_range, pt_range, ct_range, rad_range)
        print(
            f"Training config for {pretty_label}: {active_cfg['name']} "
            f"(side_band_edges={active_cfg['side_band_edges']}, "
            f"bkg_fraction_max={active_cfg['bkg_fraction_max']}, "
            f"efficiency={active_cfg['efficiency_min']:.3f}-{active_cfg['efficiency_max']:.3f}, "
            f"mc_use_full_centrality={active_cfg['mc_use_full_centrality']}, "
            f"mc_centrality_range={active_cfg['mc_centrality_range']}, "
            f"variables={active_cfg['training_variables']})"
        )

        data_root, mc_root = self._make_snapshot_for_bin(pt_range, ct_range, cen_range, label, active_cfg, rad_range)
        if self.mc_closure_test:
            print(f"[MCClosure] Saved reconstructed snapshots with model_output=1 for {pretty_label}; skip BDT training.")
            print(f"Completed processing for {pretty_label}\n")
            return
        bin_data_hdl, bin_mc_hdl = self._read_handlers(data_root, mc_root)

        if bin_mc_hdl is None or len(bin_mc_hdl) == 0:
            msg = f"Skipping bin (no MC): {pretty_label}"
            print(msg)
            self.training_failures.append(msg)
            return
        if bin_data_hdl is None or len(bin_data_hdl) == 0:
            msg = f"Skipping bin (no data): {pretty_label}"
            print(msg)
            self.training_failures.append(msg)
            return

        side_band_edges = active_cfg['side_band_edges']
        side_band_sel_data = f"(fMassH3L<{side_band_edges[0]} or fMassH3L>{side_band_edges[1]})"
        side_band_sel_mc = f"(fMassH3L>{side_band_edges[0]} and fMassH3L<{side_band_edges[1]})"
        bin_data_hdl.apply_preselections(side_band_sel_data)
        bin_mc_hdl.apply_preselections(side_band_sel_mc)
        if len(bin_mc_hdl) == 0:
            msg = f"Skipping bin after signal-window MC preselection (no MC): {pretty_label}"
            print(msg)
            self.training_failures.append(msg)
            return
        if len(bin_data_hdl) == 0:
            msg = f"Skipping bin after side-band data preselection (no data): {pretty_label}"
            print(msg)
            self.training_failures.append(msg)
            return
        bin_mc_hdl, bin_data_hdl = self._balance_and_prepare(
            bin_mc_hdl,
            bin_data_hdl,
            training_variables=active_cfg['training_variables'],
            bkg_fraction_max=active_cfg['bkg_fraction_max'])
        if len(bin_mc_hdl) == 0 or len(bin_data_hdl) == 0:
            msg = f"Skipping bin after balancing (MC={len(bin_mc_hdl)}, Data={len(bin_data_hdl)}): {pretty_label}"
            print(msg)
            self.training_failures.append(msg)
            return
        print(f"Training set sizes after balancing: MC={len(bin_mc_hdl)}, Data={len(bin_data_hdl)}")

        bin_model_hdl = self._train_and_save_model_per_bin(bin_mc_hdl, bin_data_hdl, output_label, pretty_label, active_cfg)
        if bin_model_hdl is not None:
            try:
                if not self._predict_and_rewrite_data_file(data_root, bin_model_hdl, column_name="model_output"):
                    self.training_failures.append(f'Failed to predict snapshot for {pretty_label}.')
            except Exception as e:
                print(f"Warning: failed to predict-and-rewrite snapshot for {pretty_label}: {e}")
                self.training_failures.append(f'Failed to predict snapshot for {pretty_label}: {e}')
        print(f"Completed processing for {pretty_label}\n")

    def run(self):
        print("Using snapshot dir:", self.snapshot_dir)
        print("Using models dir:", self.models_dir)
        print("mix_mode:", self.mix_mode)
        if self.use_split_matter_antimatter:
            print(f"Matter split training: enabled, is_matter={self.is_matter}, suffix='{self.matter_suffix}'")
        if self.dynamic_its_cluster_selection:
            print(f"Dynamic ITS cluster selection: {self.dynamic_its_cluster_selection}")
        print(f"BDT efficiency grid: {self.efficiency_min:.3f} -> {self.efficiency_max:.3f} ({self.npoints_for_effi} points)")
        print(f"MC closure test: {'enabled' if self.mc_closure_test else 'disabled'}")
        if self.mc_closure_test:
            print(f"MC closure generated binning: {'enabled' if self.mc_closure_use_generated_binning else 'disabled'}")
        print(f"Training QA plots: {'enabled' if self.make_training_qa else 'disabled'}")
        print(f"Skip existing training outputs: {'enabled' if self.skip_existing_training_outputs else 'disabled'}")
        print(f"Score-efficiency retraining attempts: {self.score_efficiency_max_retrain_attempts}")

        if self.mix_mode == 'pt_ct':
            if self.pt_bins is None or self.ct_bins is None:
                raise ValueError("mix_mode 'pt_ct' requires 'pt_bins' (1D edges) and 'ct_bins' (list of ct edges per pt).")
            for i_pt, (pt_min, pt_max) in enumerate(zip(self.pt_bins[:-1], self.pt_bins[1:])):
                if i_pt >= len(self.ct_bins):
                    raise ValueError(f'ct_bins missing for pT bin index {i_pt}.')
                if len(self.ct_bins[i_pt]) < 2:
                    raise ValueError(f'ct_bins invalid for pT bin index {i_pt}.')
                for ct_min, ct_max in zip(self.ct_bins[i_pt][:-1], self.ct_bins[i_pt][1:]):
                    self._process_training_unit((pt_min, pt_max), (ct_min, ct_max), None)

        elif self.mix_mode == 'rad_ct':
            if self.rad_bins is None or self.ct_bins_by_rad is None:
                raise ValueError("mix_mode 'rad_ct' requires 'rad_bins' (1D edges) and 'ct_bins_by_rad' (list of ct edges per DecayRadius bin).")
            for i_rad, (rad_min, rad_max) in enumerate(zip(self.rad_bins[:-1], self.rad_bins[1:])):
                if self.target_rad_ranges and not self._range_matches(self.target_rad_ranges, (rad_min, rad_max)):
                    continue
                if i_rad >= len(self.ct_bins_by_rad):
                    raise ValueError(f'ct_bins_by_rad missing for radius bin index {i_rad}.')
                if len(self.ct_bins_by_rad[i_rad]) < 2:
                    raise ValueError(f'ct_bins_by_rad invalid for radius bin index {i_rad}.')
                for ct_min, ct_max in zip(self.ct_bins_by_rad[i_rad][:-1], self.ct_bins_by_rad[i_rad][1:]):
                    if self.target_ct_ranges and not self._range_matches(self.target_ct_ranges, (ct_min, ct_max)):
                        continue
                    self._process_training_unit(None, (ct_min, ct_max), None, (rad_min, rad_max))

        elif self.mix_mode == 'cen_pt':
            if self.cen_bins is None:
                raise ValueError("mix_mode 'cen_pt' requires 'cen_bins'.")
            pt_by_cen = self.pt_bins_by_centrality if self.pt_bins_by_centrality is not None else self.pt_bins
            if pt_by_cen is None:
                raise ValueError("mix_mode 'cen_pt' requires 'pt_bins' or 'pt_bins_by_centrality'.")
            if len(self.cen_bins) < 2:
                raise ValueError("cen_bins must contain at least two edges.")
            for i_cen, (cen_min, cen_max) in enumerate(zip(self.cen_bins[:-1], self.cen_bins[1:])):
                if self.target_cen_ranges and not self._range_matches(self.target_cen_ranges, (cen_min, cen_max)):
                    continue
                if i_cen >= len(pt_by_cen):
                    raise ValueError(f'pT bins missing for centrality index {i_cen}.')
                pt_edges = pt_by_cen[i_cen]
                if pt_edges is None or len(pt_edges) < 2:
                    raise ValueError(f'pT bins invalid for centrality index {i_cen}.')
                for pt_min, pt_max in zip(pt_edges[:-1], pt_edges[1:]):
                    if self.target_pt_ranges and not self._range_matches(self.target_pt_ranges, (pt_min, pt_max)):
                        continue
                    self._process_training_unit((pt_min, pt_max), None, (cen_min, cen_max))

        elif self.mix_mode == 'pt_ct_single':
            pt_range = self.pt_bin if self.pt_bin is not None else self._ensure_range(self.pt_bins, 'pt_bins')
            ct_range = self.ct_bin if self.ct_bin is not None else self._ensure_range(self.ct_bins, 'ct_bins')
            self._process_training_unit(pt_range, ct_range, None)

        elif self.mix_mode == 'pt_single':
            pt_ranges = []
            if self.pt_bin is not None:
                pt_ranges = [self._ensure_range(self.pt_bin, 'pt_bin')]
            elif self.pt_bins_single is not None:
                if len(self.pt_bins_single) < 2:
                    raise ValueError("pt_bins_single must contain at least two edges.")
                pt_ranges = list(zip(self.pt_bins_single[:-1], self.pt_bins_single[1:]))
            elif self.pt_bins is not None:
                if len(self.pt_bins) < 2:
                    raise ValueError("pt_bins must contain at least two edges for pt-single mode.")
                pt_ranges = list(zip(self.pt_bins[:-1], self.pt_bins[1:]))
            else:
                raise ValueError("mix_mode 'pt_single' requires 'pt_bin', 'pt_bins_single' or 'pt_bins'.")

            for pt_range in pt_ranges:
                self._process_training_unit(pt_range, None, None)

        elif self.mix_mode == 'ct_single':
            # optional pt filter for all ct bins
            pt_range = None
            if self.pt_bin is not None:
                pt_range = self._ensure_range(self.pt_bin, 'pt_bin')
            elif self.pt_bins is not None and len(self.pt_bins) == 2:
                pt_range = (self.pt_bins[0], self.pt_bins[1])

            ct_ranges = []
            if self.ct_bin is not None:
                ct_ranges = [self._ensure_range(self.ct_bin, 'ct_bin')]
            elif self.ct_bins_single is not None:
                if len(self.ct_bins_single) < 2:
                    raise ValueError("ct_bins_single must contain at least two edges.")
                ct_ranges = list(zip(self.ct_bins_single[:-1], self.ct_bins_single[1:]))
            elif self.ct_bins is not None:
                if len(self.ct_bins) < 2:
                    raise ValueError("ct_bins must contain at least two edges for ct-single mode.")
                # if a single pair is given, this gracefully handles it as well
                ct_ranges = list(zip(self.ct_bins[:-1], self.ct_bins[1:])) if isinstance(self.ct_bins[0], (int, float)) else []
                if not ct_ranges:
                    raise ValueError("ct_bins must be a 1D edge list for ct-single mode; use ct_bins_single for multiple bins.")
            else:
                raise ValueError("mix_mode 'ct_single' requires 'ct_bin', 'ct_bins_single' or 1D 'ct_bins'.")

            for ct_range in ct_ranges:
                self._process_training_unit(pt_range, ct_range, None)

        else:
            raise ValueError(f"Unsupported mix_mode '{self.mix_mode}'.")

        if self.training_unit_count == 0:
            self.training_failures.append('No training bins selected.')
        print("***All Training done.***")
        print(f"[Summary] Saved {len(self.score_efficiency_files)} score-efficiency arrays in {self.WP_dir}")
        if self.training_failures:
            print("[Summary] Training bins with missing score-efficiency arrays or skipped inputs:")
            for msg in self.training_failures:
                print(f"  - {msg}")
            return 1
        return 0
