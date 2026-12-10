#include <h3l/working_point/WorkingPoint.h>

WpSummary::WpSummary(const WpConfiguration &options) {
  auto &matterSuffix = options.matterSuffix;
  auto &out_dir = options.out_dir;
  auto &name_suffix = options.name_suffix;
  auto &wp_output_filename = options.wp_output_filename;
  auto &target_pt_range = options.target_pt_range;
  auto &target_rad_range = options.target_rad_range;
  auto &target_rad_ranges = options.target_rad_ranges;
  auto &target_ct_range = options.target_ct_range;
  auto &target_cen_range = options.target_cen_range;
  // working point summary file (always rewritten)
  if (!wp_output_filename.empty()) {
    wp_txt = out_dir + "/" + InsertSuffixBeforeExtension(wp_output_filename, matterSuffix, ".txt");
  } else {
    wp_txt = out_dir + "/WorkingPoint_" + name_suffix + matterSuffix + ".txt";
  }
  const bool targeted_run =
      target_cen_range.size() == 2 ||
      target_pt_range.size() == 2 ||
      target_rad_range.size() == 2 ||
      !target_rad_ranges.empty() ||
      target_ct_range.size() == 2;
  if (targeted_run && !wp_txt.empty()) {
    std::ifstream existing_wp(wp_txt.c_str());
    std::string line;
    while (std::getline(existing_wp, line)) {
      if (!line.empty()) wp_lines.push_back(line);
    }
  }

  wp_format = format_from_mix(options.mix_mode);
  wp_format = detect_format_from_lines(wp_format);
}

WPFormat WpSummary::format_from_mix(const std::string &mode) {
    if(mode == "cen_pt") return WPFormat::CenPt;
    if(mode == "pt_ct" || mode == "pt_ct_single") return WPFormat::PtCt;
    if(mode == "rad_ct") return WPFormat::RadCt;
    if(mode == "pt_single") return WPFormat::PtOnly;
    if(mode == "ct_single") return WPFormat::CtOnly;
    return WPFormat::Full; // fallback keeps legacy 6-column boundaries
}

std::string WpSummary::header_for_format(WPFormat fmt) {
    switch(fmt){
      case WPFormat::CenPt: return std::string("# cenmin cenmax ptmin ptmax best_score best_eff max_significance");
      case WPFormat::PtCt:  return std::string("# ptmin ptmax ctmin ctmax best_score best_eff max_significance");
      case WPFormat::RadCt: return std::string("# radmin radmax ctmin ctmax best_score best_eff max_significance");
      case WPFormat::PtOnly:return std::string("# ptmin ptmax best_score best_eff max_significance");
      case WPFormat::CtOnly:return std::string("# ctmin ctmax best_score best_eff max_significance");
      default:              return std::string("# cenmin cenmax ptmin ptmax ctmin ctmax best_score best_eff max_significance");
    }
}

WPFormat WpSummary::detect_format_from_lines(WPFormat current) {
    for(const auto &ln : wp_lines){
      if(ln.rfind("#",0)!=0) continue;
      if(ln.find("ptmin ptmax ctmin ctmax") != std::string::npos) return WPFormat::PtCt;
      if(ln.find("radmin radmax ctmin ctmax") != std::string::npos) return WPFormat::RadCt;
      if(ln.find("cenmin cenmax ptmin ptmax") != std::string::npos) return WPFormat::CenPt;
      if(ln.find("ptmin ptmax best_score") != std::string::npos) return WPFormat::PtOnly;
      if(ln.find("ctmin ctmax best_score") != std::string::npos) return WPFormat::CtOnly;
      if(ln.find("ctmin ctmax") != std::string::npos) return WPFormat::Full;
    }
    return current;
}

std::string WpSummary::make_key_string(double cenmin, double cenmax, double ptmin, double ptmax,
                                    double radmin, double radmax, double ctmin, double ctmax) {
    switch(wp_format){
      case WPFormat::CenPt: return std::string(Form("%g %g %g %g", cenmin, cenmax, ptmin, ptmax));
      case WPFormat::PtCt:  return std::string(Form("%g %g %g %g", ptmin, ptmax, ctmin, ctmax));
      case WPFormat::RadCt: return std::string(Form("%g %g %g %g", radmin, radmax, ctmin, ctmax));
      case WPFormat::PtOnly:return std::string(Form("%g %g", ptmin, ptmax));
      case WPFormat::CtOnly:return std::string(Form("%g %g", ctmin, ctmax));
      default:              return std::string(Form("%g %g %g %g %g %g", cenmin, cenmax, ptmin, ptmax, ctmin, ctmax));
    }
}

std::string WpSummary::parse_line_key(const std::string &line) {
    if(line.empty() || line[0]=='#') return std::string();
    std::stringstream ss(line);
    std::vector<double> vals; double v;
    while(ss>>v) vals.push_back(v);
    if(wp_format == WPFormat::Full && vals.size() >= 6){
      return make_key_string(vals[0], vals[1], vals[2], vals[3], -1.0, -1.0, vals[4], vals[5]);
    }
    if(wp_format == WPFormat::CenPt && vals.size() >= 4){
      return make_key_string(vals[0], vals[1], vals[2], vals[3], -1.0, -1.0, -1.0, -1.0);
    }
    if(wp_format == WPFormat::PtCt && vals.size() >= 4){
      return make_key_string(-1.0, -1.0, vals[0], vals[1], -1.0, -1.0, vals[2], vals[3]);
    }
    if(wp_format == WPFormat::RadCt && vals.size() >= 4){
      return make_key_string(-1.0, -1.0, -1.0, -1.0, vals[0], vals[1], vals[2], vals[3]);
    }
    if(wp_format == WPFormat::PtOnly && vals.size() >= 2){
      return make_key_string(-1.0, -1.0, vals[0], vals[1], -1.0, -1.0, -1.0, -1.0);
    }
    if(wp_format == WPFormat::CtOnly && vals.size() >= 2){
      return make_key_string(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, vals[0], vals[1]);
    }
    return std::string();
}

void WpSummary::upsert_wp_line(bool hasCen, bool hasPt, bool hasRad, bool hasCt,
                               double cenmin, double cenmax, double ptmin, double ptmax,
                               double radmin, double radmax, double ctmin, double ctmax,
                               double bestScore, double bestEff, double bestSig) {
    double cenmin_w = hasCen ? cenmin : -1.0;
    double cenmax_w = hasCen ? cenmax : -1.0;
    double ptmin_w  = hasPt  ? ptmin  : -1.0;
    double ptmax_w  = hasPt  ? ptmax  : -1.0;
    double radmin_w = hasRad ? radmin : -1.0;
    double radmax_w = hasRad ? radmax : -1.0;
    double ctmin_w  = hasCt  ? ctmin  : -1.0;
    double ctmax_w  = hasCt  ? ctmax  : -1.0;
    std::string key = make_key_string(cenmin_w, cenmax_w, ptmin_w, ptmax_w, radmin_w, radmax_w, ctmin_w, ctmax_w);
    std::string newline;
    if(wp_format == WPFormat::PtOnly || wp_format == WPFormat::CtOnly ||
       wp_format == WPFormat::CenPt || wp_format == WPFormat::PtCt ||
       wp_format == WPFormat::RadCt || wp_format == WPFormat::Full){
      newline = Form("%s %g %g %g", key.c_str(), bestScore, bestEff, bestSig);
    }
    bool replaced=false;
    for(size_t i=0;i<wp_lines.size();++i){
      std::string existing_key = parse_line_key(wp_lines[i]);
      if(existing_key.empty()) continue;
      if(key == existing_key) {
        if(!replaced){
          wp_lines[i] = newline; // replace first occurrence
          replaced = true;
        } else {
          wp_lines[i].clear();   // drop duplicate occurrences
        }
      }
    }
    if(!replaced){
      // ensure header exists once (only when header string is non-empty)
      std::string hdr = header_for_format(wp_format);
      if(!hdr.empty() && (wp_lines.empty() || wp_lines[0].rfind("#",0)!=0)){
        wp_lines.insert(wp_lines.begin(), hdr);
      }
      wp_lines.push_back(newline);
    }
}

void WpSummary::Write() {
  // write back summary file
  {
    std::vector<std::string> cleaned;
    cleaned.reserve(wp_lines.size());
    for(const auto &ln : wp_lines){
      if(ln.empty()) continue;
      cleaned.push_back(ln);
    }
    std::string hdr = header_for_format(wp_format);
    if(!hdr.empty() && (cleaned.empty() || cleaned[0].rfind("#",0)!=0)){
      cleaned.insert(cleaned.begin(), hdr);
    }
    std::ofstream ofs_wp_out(wp_txt.c_str());
    if(!ofs_wp_out){ throw std::runtime_error("Cannot write WP summary: " + wp_txt); }
    for(const auto &ln : cleaned) ofs_wp_out << ln << "\n";
    ofs_wp_out.close();
    if(!ofs_wp_out){ throw std::runtime_error("Failed writing WP summary: " + wp_txt); }
  }
}
