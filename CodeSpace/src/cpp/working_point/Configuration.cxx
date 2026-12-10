#include <h3l/working_point/WorkingPoint.h>

WpConfiguration::WpConfiguration(const json &raw_cfg, const json &cfg, const char *mix_mode_override) {
  combinePeriod = raw_cfg.value("execution", json::object()).value("combine_period", false);
  mcClosureTest = raw_cfg.value("execution", json::object()).value("mc_closure_test", false);
  matterSuffix = MatterSuffixFromRawConfig(raw_cfg);

  // required fields
  trained_data_dir = cfg.value("trained_data_dir", std::string(""));
  tree_name       = cfg.value("tree_name", std::string("O2hypcands"));
  tree_name_mc    = cfg.value("tree_name_mc", std::string("O2mchypcands"));
  score_eff_dir   = cfg.value("score_eff_dir", std::string(""));
  out_dir         = cfg.value("out_dir", std::string("WP_output"));
  mix_mode_cfg    = cfg.value("mix_mode", std::string("pt_ct"));
  if (mix_mode_override && std::string(mix_mode_override).size() > 0) {
    mix_mode_cfg = std::string(mix_mode_override);
  }
  mix_mode = NormalizeMixMode(mix_mode_cfg);
  name_suffix = std::string("mode_") + mix_mode;

  auto wp_mode_to_profile_key = [](const std::string &m){
    if(m == "cen_pt") return std::string("bdt_spectrum");
    if(m == "pt_ct" || m == "pt_ct_single") return std::string("pt_ct");
    if(m == "rad_ct") return std::string("rad_ct");
    if(m == "ct_single") return std::string("ct_single");
    return std::string();
  };

  if (raw_cfg.contains("common") && raw_cfg["common"].is_object()) {
    const auto &common = raw_cfg["common"];
    if (common.contains("wp_files") && common["wp_files"].is_object()) {
      const std::string profileKey = wp_mode_to_profile_key(mix_mode);
      if (!profileKey.empty() && common["wp_files"].contains(profileKey) && common["wp_files"][profileKey].is_string()) {
        wp_output_filename = NormalizeWpFilename(common["wp_files"][profileKey].get<std::string>());
      }
    }
  }
  pt_bins = cfg.value("pt_bins", std::vector<double>{});
  rad_bins = cfg.value("rad_bins", std::vector<double>{});

  if(cfg.contains("ct_bins")){
    try {
      ct_bins = cfg.at("ct_bins").get<std::vector<std::vector<double>>>();
    } catch(...){
      try {
        auto flat_ct = cfg.at("ct_bins").get<std::vector<double>>();
        if(!flat_ct.empty()) ct_bins.push_back(flat_ct);
      } catch(...){
        ct_bins.clear();
      }
    }
  }
  ct_bins_single = cfg.value("ct_bins_single", std::vector<double>{});
  ct_bins_by_rad = cfg.value("ct_bins_by_rad", std::vector<std::vector<double>>{});
  cen_bins = cfg.value("cen_bins", std::vector<double>{});
  pt_bins_by_centrality = cfg.value("pt_bins_by_centrality", std::vector<std::vector<double>>{});
  pt_bins_single = cfg.value("pt_bins_single", std::vector<double>{});
  const json common = raw_cfg.value("common", json::object());
  const json params = common.value("parameters", json::object());
  mass_min = params.value("mass_min", 2.96);
  mass_max = params.value("mass_max", 3.04);
  mass_nbins = params.value("mass_nbins_data", 50);
  side_low  = cfg.value("sideband_low", std::vector<double>{2.96, 2.98});
  side_high = cfg.value("sideband_high", std::vector<double>{3.005, 3.04});
  analysisresults_path = cfg.value("analysisresults_path", std::string(""));
  n_events_hist = cfg.value("n_events_hist", std::string(""));
  spectrum_file = cfg.value("spectrum_file", std::string(""));
  mc_path = cfg.value("mc_path", std::string(""));
  analysisresults_paths = cfg.contains("analysisresults_paths")
      ? JsonStringVector(cfg["analysisresults_paths"])
      : std::vector<std::string>{};
  mc_paths = cfg.contains("mc_paths")
      ? JsonStringVector(cfg["mc_paths"])
      : std::vector<std::string>{};
  if (analysisresults_paths.empty() && !analysisresults_path.empty()) analysisresults_paths.push_back(analysisresults_path);
  if (mc_paths.empty() && !mc_path.empty()) mc_paths.push_back(mc_path);
  basic_selection_data = cfg.value("basic_selection_data", std::string(""));
  signal_sigma_mult = cfg.value("signal_window_sigma", 3.0);
  min_entries_for_fit   = cfg.value("min_entries_for_fit", 50);
  max_chi2_ndf       = cfg.value("max_chi2_ndf", 5.0);
  max_sideband_rel_diff = cfg.value("max_sideband_rel_diff", 0.5);
  aliceperformance    = cfg.value("performance", false);
  period_text = cfg.value("period_text", std::string("LHC23PbPb apass5"));
  additional_text = cfg.value("additional_pave_text", std::string(""));
  target_pt_range = cfg.value("target_pt_range", std::vector<double>{});
  target_rad_range = cfg.value("target_rad_range", std::vector<double>{});
  target_rad_ranges =
      cfg.value("target_rad_ranges", std::vector<std::vector<double>>{});
  target_ct_range = cfg.value("target_ct_range", std::vector<double>{});
  target_cen_range = cfg.value("target_cen_range", std::vector<double>{});
  yield_eff_range = cfg.value("yield_eff_range", std::vector<double>{0.5, 0.9});
  use_spectrum_default = cfg.value("use_spectrum", true);

  if (cfg.contains("use_spectrum_override") && cfg["use_spectrum_override"].is_array()) {
    use_spectrum_rules = ParseUseSpectrumRules(cfg["use_spectrum_override"]);
  }
  use_spectrum_may_be_needed = use_spectrum_default;
  for (const auto &rule : use_spectrum_rules) {
    if (rule.useSpectrum) {
      use_spectrum_may_be_needed = true;
      break;
    }
  }
  enable_mt = cfg.value("enable_implicit_mt", false);
  prefit_sidebands = cfg.value("prefit_sidebands", false);
  save_score_fit_frames = cfg.value("save_score_fit_frames", false);
  wp_progress_every = std::max(1, cfg.value("progress_every", 10));
  background_order_auto = false;
  background_order = 1;
  if (cfg.contains("background_order") && cfg["background_order"].is_string()) {
    std::string orderMode = cfg["background_order"].get<std::string>();
    std::transform(orderMode.begin(), orderMode.end(), orderMode.begin(), ::tolower);
    background_order_auto = (orderMode == "auto");
    if (!background_order_auto) background_order = (orderMode == "2") ? 2 : 1;
  } else {
    background_order = std::max(1, std::min(2, cfg.value("background_order", 1)));
  }
  background_order2_min_delta_chi2 =
      cfg.value("background_order2_min_delta_chi2", 0.5);
}

bool UseWpSpectrumForContext(const WpConfiguration &options, const BinContext &ctx) {
  auto &mix_mode = options.mix_mode;
  auto &use_spectrum_default = options.use_spectrum_default;
  auto &use_spectrum_rules = options.use_spectrum_rules;

    bool value = use_spectrum_default;
    for (const auto &rule : use_spectrum_rules) {
      if (!ModesMatch(rule.modes, mix_mode)) continue;
      if (!rule.centralityRanges.empty()) {
        if (!ctx.hasCen) continue;
        bool matchedCen = false;
        for (const auto &range : rule.centralityRanges) {
          if (RangeMatches(range.first, range.second, ctx.cenmin, ctx.cenmax)) {
            matchedCen = true;
            break;
          }
        }
        if (!matchedCen) continue;
      }
      value = rule.useSpectrum;
    }
    return value;
}
