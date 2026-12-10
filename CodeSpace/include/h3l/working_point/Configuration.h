#ifndef H3L_WORKING_POINT_CONFIGURATION_H
#define H3L_WORKING_POINT_CONFIGURATION_H

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <TString.h>
#include <nlohmann/json.hpp>

using json = nlohmann::json;

// tiny helper
static std::string read_file_to_string(const std::string &path) {
  std::ifstream ifs(path);
  if(!ifs) return std::string();
  std::stringstream ss; ss << ifs.rdbuf();
  return ss.str();
}

static std::string NormalizeMixMode(std::string mode) {
  std::transform(mode.begin(), mode.end(), mode.begin(), ::tolower);
  std::replace(mode.begin(), mode.end(), '-', '_');
  if (mode == "ptct") return "pt_ct";
  if (mode == "radct") return "rad_ct";
  if (mode == "decayradiusct" || mode == "decay_radius_ct") return "rad_ct";
  if (mode == "cenpt") return "cen_pt";
  if (mode == "ptctsingle") return "pt_ct_single";
  if (mode == "ptsingle") return "pt_single";
  if (mode == "ctsingle") return "ct_single";
  return mode;
}

static std::string NormalizeWpFilename(std::string name) {
  const std::string kPrefix = "WorkingPoint_";
  const std::string kDoublePrefix = kPrefix + kPrefix;
  while (name.rfind(kDoublePrefix, 0) == 0) {
    name.erase(0, kPrefix.size());
  }
  if (!name.empty() && !(name.size() > 4 && name.substr(name.size() - 4) == ".txt")) {
    name += ".txt";
  }
  return name;
}

static std::vector<std::string> JsonStringVector(const json &j) {
  std::vector<std::string> out;
  if (j.is_string()) {
    out.push_back(j.get<std::string>());
  } else if (j.is_array()) {
    for (const auto &v : j) {
      if (v.is_string() && !v.get<std::string>().empty()) out.push_back(v.get<std::string>());
    }
  }
  return out;
}

static std::string EdgeToToken(double x) {
  if (std::fabs(x - std::round(x)) < 1e-6) return std::to_string((int)std::llround(x));
  char buf[32];
  snprintf(buf, sizeof(buf), "%g", x);
  return std::string(buf);
}

struct WpUseSpectrumRule {
  bool useSpectrum = true;
  std::vector<std::pair<double, double>> centralityRanges;
  std::vector<std::string> modes;
};

static bool RangeMatches(double lo, double hi, double targetLo, double targetHi) {
  return std::fabs(lo - targetLo) < 1e-6 && std::fabs(hi - targetHi) < 1e-6;
}

static std::vector<std::pair<double, double>> ParseRangeList(const json &j) {
  std::vector<std::pair<double, double>> ranges;
  if (!j.is_array()) return ranges;

  auto append_if_range = [&](const json &r) {
    if (!r.is_array() || r.size() != 2 || !r[0].is_number() || !r[1].is_number()) return;
    const double lo = r[0].get<double>();
    const double hi = r[1].get<double>();
    if (std::isfinite(lo) && std::isfinite(hi) && hi > lo) ranges.emplace_back(lo, hi);
  };

  if (j.size() == 2 && j[0].is_number() && j[1].is_number()) {
    append_if_range(j);
  } else {
    for (const auto &r : j) append_if_range(r);
  }
  return ranges;
}

static std::vector<std::string> ParseModeList(const json &j) {
  std::vector<std::string> modes;
  if (j.is_string()) {
    modes.push_back(NormalizeMixMode(j.get<std::string>()));
  } else if (j.is_array()) {
    for (const auto &v : j) {
      if (v.is_string()) modes.push_back(NormalizeMixMode(v.get<std::string>()));
    }
  }
  return modes;
}

static bool ModesMatch(const std::vector<std::string> &modes, const std::string &mixMode) {
  if (modes.empty()) return true;
  const std::string normalized = NormalizeMixMode(mixMode);
  return std::find(modes.begin(), modes.end(), normalized) != modes.end();
}

static std::vector<WpUseSpectrumRule> ParseUseSpectrumRules(const json &j) {
  std::vector<WpUseSpectrumRule> rules;
  if (!j.is_array()) return rules;
  for (const auto &entry : j) {
    if (!entry.is_object()) continue;
    WpUseSpectrumRule rule;
    rule.useSpectrum = entry.value("use_spectrum", entry.value("enabled", true));
    if (entry.contains("centrality_range")) {
      rule.centralityRanges = ParseRangeList(entry["centrality_range"]);
    } else if (entry.contains("centrality_ranges")) {
      rule.centralityRanges = ParseRangeList(entry["centrality_ranges"]);
    } else if (entry.contains("cen_range")) {
      rule.centralityRanges = ParseRangeList(entry["cen_range"]);
    } else if (entry.contains("cen_ranges")) {
      rule.centralityRanges = ParseRangeList(entry["cen_ranges"]);
    }
    if (entry.contains("modes")) rule.modes = ParseModeList(entry["modes"]);
    else if (entry.contains("mode")) rule.modes = ParseModeList(entry["mode"]);
    rules.push_back(rule);
  }
  return rules;
}

static std::string SanitizePeriodTag(std::string tag) {
  for (auto &c : tag) {
    const unsigned char uc = static_cast<unsigned char>(c);
    if (!std::isalnum(uc) && c != '_' && c != '-') c = '_';
  }
  return tag;
}

static std::string CombinedPeriodTag(const json &periods) {
  std::string out;
  if (!periods.is_array()) return "combined_period";
  for (size_t i = 0; i < periods.size(); ++i) {
    std::string tag = Form("period%zu", i);
    if (periods[i].is_object() && periods[i].contains("tag") && periods[i]["tag"].is_string()) {
      tag = periods[i]["tag"].get<std::string>();
    }
    tag = SanitizePeriodTag(tag);
    if (tag.empty()) continue;
    if (!out.empty()) out += "_";
    out += tag;
  }
  return out.empty() ? "combined_period" : out;
}

static std::string CombinedTopDir(const std::string &path, const std::string &tag, const bool flat = false) {
  if (flat) return path;
  std::filesystem::path p(path);
  return (p.parent_path() / tag).string();
}

static std::string CombinedSubDir(const std::string &path, const std::string &tag, const bool flat = false) {
  if (flat) return path;
  std::filesystem::path p(path);
  return (p.parent_path().parent_path() / tag / p.filename()).string();
}

static std::string NormalizeMatterTag(std::string value) {
  std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c){ return std::tolower(c); });
  std::replace(value.begin(), value.end(), '-', '_');
  if(value == "matter" || value == "m") return "matter";
  if(value == "antimatter" || value == "anti_matter" || value == "anti" || value == "a") return "antimatter";
  return "both";
}

static std::string MatterSuffixFromRawConfig(const json &raw_cfg) {
  const json analysis = raw_cfg.value("analysis", json::object());
  const json selection = analysis.value("selection", json::object());
  const bool enabled = selection.value("use_split_matter_antimatter",
                       analysis.value("use_split_matter_antimatter", false));
  if(!enabled) return "";
  const std::string tag = NormalizeMatterTag(selection.value("is_matter", std::string("both")));
  if(tag == "matter" || tag == "antimatter") return "_" + tag;
  return "";
}

static std::string InsertSuffixBeforeExtension(std::string name, const std::string &suffix, const std::string &ext) {
  if(suffix.empty() || name.empty()) return name;
  if(name.size() >= ext.size() && name.substr(name.size() - ext.size()) == ext) {
    name.insert(name.size() - ext.size(), suffix);
  } else {
    name += suffix;
  }
  return name;
}

static json ResolveWpConfig(const json &raw_cfg) {
  if (!raw_cfg.is_object()) return raw_cfg;
  if (raw_cfg.contains("preprocess") && raw_cfg["preprocess"].is_object() &&
      raw_cfg["preprocess"].contains("wp") && raw_cfg["preprocess"]["wp"].is_object()) {
    json cfg = raw_cfg["preprocess"]["wp"];

    const json common = raw_cfg.value("common", json::object());
    const json paths = common.value("path", json::object());
    const json binning = common.value("binning", json::object());
    const json selection = common.value("selection", json::object());
    const json treeNames = common.value("tree_names", json::object());
    const json eventHist = common.value("event_hist", json::object());
    const json params = common.value("parameters", json::object());
    const json periods = common.value("periods", json::array());
    const json execution = raw_cfg.value("execution", json::object());
    const bool combinePeriod = execution.value("combine_period", false);

    auto set_if_missing = [&](const char *targetKey, const std::vector<std::string> &sourceKeys) {
      if (cfg.contains(targetKey)) return;
      for (const auto &k : sourceKeys) {
        if (paths.contains(k) && !paths[k].is_null()) {
          cfg[targetKey] = paths[k];
          return;
        }
      }
    };

    set_if_missing("trained_data_dir", {"snapshot_dir"});
    set_if_missing("analysisresults_path", {"analysisresults_path"});
    set_if_missing("mc_path", {"mc_path"});
    set_if_missing("score_eff_dir", {"wp_dir"});
    set_if_missing("out_dir", {"wp_dir"});
    set_if_missing("spectrum_file", {"spectrum_file"});

    if (combinePeriod && periods.is_array() && !periods.empty()) {
      const std::string tag = CombinedPeriodTag(periods);
      const bool flatCombinedOutput = execution.value("flat_combined_output", false);
      cfg["combined_period_tag"] = tag;
      cfg["period_text"] = tag;
      if (cfg.contains("trained_data_dir") && cfg["trained_data_dir"].is_string()) {
        cfg["trained_data_dir"] = CombinedTopDir(cfg["trained_data_dir"].get<std::string>(), tag, flatCombinedOutput);
      }
      if (cfg.contains("score_eff_dir") && cfg["score_eff_dir"].is_string()) {
        cfg["score_eff_dir"] = CombinedSubDir(cfg["score_eff_dir"].get<std::string>(), tag, flatCombinedOutput);
      }
      if (cfg.contains("out_dir") && cfg["out_dir"].is_string()) {
        cfg["out_dir"] = CombinedSubDir(cfg["out_dir"].get<std::string>(), tag, flatCombinedOutput);
      }
      if (!cfg.contains("analysisresults_paths")) {
        json vals = json::array();
        for (const auto &p : periods) {
          if (p.is_object() && p.contains("analysisresults_path") && p["analysisresults_path"].is_string()) {
            vals.push_back(p["analysisresults_path"]);
          }
        }
        if (!vals.empty()) cfg["analysisresults_paths"] = vals;
      }
      if (!cfg.contains("mc_paths")) {
        json vals = json::array();
        for (const auto &p : periods) {
          if (p.is_object() && p.contains("mc_path") && p["mc_path"].is_string()) {
            vals.push_back(p["mc_path"]);
          }
        }
        if (!vals.empty()) cfg["mc_paths"] = vals;
      }
    }

    if (!cfg.contains("tree_name") && treeNames.contains("data")) cfg["tree_name"] = treeNames["data"];
    if (!cfg.contains("tree_name_mc") && treeNames.contains("mc")) cfg["tree_name_mc"] = treeNames["mc"];
    if (!cfg.contains("n_events_hist") && eventHist.contains("n_events_hist")) cfg["n_events_hist"] = eventHist["n_events_hist"];
    if (!cfg.contains("basic_selection_data") && selection.contains("basic_selection_data")) {
      cfg["basic_selection_data"] = selection.value("basic_selection_data", "");
    }

    auto copy_binning = [&](const char *key) {
      if (!cfg.contains(key) && binning.contains(key)) cfg[key] = binning[key];
    };
    copy_binning("cen_bins");
    copy_binning("pt_bins_by_centrality");
    copy_binning("pt_bins");
    copy_binning("rad_bins");
    copy_binning("ct_bins_single");
    copy_binning("pt_bins_single");
    if (!cfg.contains("ct_bins") && binning.contains("ct_bins_by_pt")) {
      cfg["ct_bins"] = binning["ct_bins_by_pt"];
    }
    if (!cfg.contains("ct_bins_by_rad") && binning.contains("ct_bins_by_rad")) {
      cfg["ct_bins_by_rad"] = binning["ct_bins_by_rad"];
    }

    if (!cfg.contains("mix_mode") &&
        raw_cfg.contains("execution") && raw_cfg["execution"].is_object()) {
      const auto &execution = raw_cfg["execution"];
      if (execution.contains("wp_mode")) {
        cfg["mix_mode"] = execution.value("wp_mode", std::string("pt_ct"));
      }
    }
    return cfg;
  }
  return raw_cfg;
}

// format helper: avoid trailing decimals in filenames
static std::string fmt_edge(double x){
  char buf[64];
  if (std::floor(x)==x) snprintf(buf, sizeof(buf), "%g", x); else snprintf(buf, sizeof(buf), "%g", x);
  return std::string(buf);
}

static std::string make_label(bool hasCen, bool hasPt, bool hasRad, bool hasCt,
                              double cenmin, double cenmax, double ptmin, double ptmax,
                              double radmin, double radmax, double ctmin, double ctmax){
  std::vector<std::string> parts;
  if(hasCen) parts.push_back(std::string("cen_") + fmt_edge(cenmin) + "_" + fmt_edge(cenmax));
  if(hasPt)  parts.push_back(std::string("pt_")  + fmt_edge(ptmin)  + "_" + fmt_edge(ptmax));
  if(hasRad) parts.push_back(std::string("rad_") + fmt_edge(radmin) + "_" + fmt_edge(radmax));
  if(hasCt)  parts.push_back(std::string("ct_")  + fmt_edge(ctmin)  + "_" + fmt_edge(ctmax));
  if(parts.empty()) return std::string("all");
  std::string out = parts[0];
  for(size_t i=1;i<parts.size();++i){ out += "_" + parts[i]; }
  return out;
}

static std::string make_desc(bool hasCen, bool hasPt, bool hasRad, bool hasCt,
                             double cenmin, double cenmax, double ptmin, double ptmax,
                             double radmin, double radmax, double ctmin, double ctmax){
  std::vector<std::string> parts;
  if(hasCen) parts.push_back(Form("centrality %.0f-%.0f", cenmin, cenmax));
  if(hasPt)  parts.push_back(Form("pT %.2f-%.2f GeV/c", ptmin, ptmax));
  if(hasRad) parts.push_back(Form("DecayRadius %.2f-%.2f cm", radmin, radmax));
  if(hasCt)  parts.push_back(Form("ct %.2f-%.2f cm", ctmin, ctmax));
  if(parts.empty()) return std::string("full phase space");
  std::string out = parts[0];
  for(size_t i=1;i<parts.size();++i){ out += std::string(", ") + parts[i]; }
  return out;
}

struct WpConfiguration {
  bool combinePeriod;
  bool mcClosureTest;
  std::string matterSuffix;
  std::string trained_data_dir;
  std::string tree_name;
  std::string tree_name_mc;
  std::string score_eff_dir;
  std::string out_dir;
  std::string mix_mode_cfg;
  std::string mix_mode;
  std::string name_suffix;
  std::string wp_output_filename;
  std::vector<double> pt_bins;
  std::vector<double> rad_bins;
  std::vector<std::vector<double>> ct_bins;
  std::vector<double> ct_bins_single;
  std::vector<std::vector<double>> ct_bins_by_rad;
  std::vector<double> cen_bins;
  std::vector<std::vector<double>> pt_bins_by_centrality;
  std::vector<double> pt_bins_single;
  double mass_min;
  double mass_max;
  int mass_nbins;
  std::vector<double> side_low;
  std::vector<double> side_high;
  std::string analysisresults_path;
  std::string n_events_hist;
  std::string spectrum_file;
  std::string mc_path;
  std::vector<std::string> analysisresults_paths;
  std::vector<std::string> mc_paths;
  std::string basic_selection_data;
  double signal_sigma_mult;
  int min_entries_for_fit;
  double max_chi2_ndf;
  double max_sideband_rel_diff;
  bool aliceperformance;
  std::string period_text;
  std::string additional_text;
  std::vector<double> target_pt_range;
  std::vector<double> target_rad_range;
  std::vector<std::vector<double>> target_rad_ranges;
  std::vector<double> target_ct_range;
  std::vector<double> target_cen_range;
  std::vector<double> yield_eff_range;
  bool use_spectrum_default;
  std::vector<WpUseSpectrumRule> use_spectrum_rules;
  bool use_spectrum_may_be_needed;
  bool enable_mt;
  bool prefit_sidebands;
  bool save_score_fit_frames;
  int wp_progress_every;
  bool background_order_auto;
  int background_order;
  double background_order2_min_delta_chi2;

  WpConfiguration(const json &raw_cfg, const json &cfg, const char *mix_mode_override);
};

#endif
