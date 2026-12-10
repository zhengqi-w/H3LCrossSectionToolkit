#include <h3l/working_point/WorkingPoint.h>

#include <h3l/core/GeneralHelper.h>

int ProcessWpBin(const WpConfiguration &options, WpInputs &inputs,
                 WpSummary &summary, const BinContext &ctx) {
  auto &combinePeriod = options.combinePeriod;
  auto &matterSuffix = options.matterSuffix;
  auto &trained_data_dir = options.trained_data_dir;
  auto &tree_name = options.tree_name;
  auto &score_eff_dir = options.score_eff_dir;
  auto &out_dir = options.out_dir;
  auto &mass_nbins = options.mass_nbins;
  auto &prefit_sidebands = options.prefit_sidebands;
  auto &save_score_fit_frames = options.save_score_fit_frames;

      printf("[WP] mode %d | %s\n", ctx.mode, ctx.desc.c_str());
      const bool use_spectrum_this_bin = UseWpSpectrumForContext(options, ctx);

      std::string label = ctx.label.empty() ? make_label(ctx.hasCen, ctx.hasPt, ctx.hasRad, ctx.hasCt,
                                                         ctx.cenmin, ctx.cenmax, ctx.ptmin, ctx.ptmax,
                                                         ctx.radmin, ctx.radmax, ctx.ctmin, ctx.ctmax)
                                            : ctx.label;
      const std::string outputLabel = label + matterSuffix;
      // snapshot and score-eff file paths aligned with BDTPreProcess labels
      std::string snap_path   = trained_data_dir + "/data_" + outputLabel + ".root";
      std::string snap_path_mc   = trained_data_dir + "/mc_" + outputLabel + ".root";
      std::string score_path  = score_eff_dir   + "/score_efficiency_array_" + outputLabel + ".txt";

      // open data
      if (gSystem->AccessPathName(snap_path.c_str())){
        const std::string msg = "missing data snapshot: " + snap_path;
        printf("  %s\n", msg.c_str());
        if (combinePeriod) throw std::runtime_error(msg);
        return -1;
      }
      // read only required columns to reduce IO on large snapshots
      ROOT::RDataFrame df(tree_name.c_str(), snap_path.c_str(), {"fMassH3L", "model_output"});
      bool has_mc_snapshot = (gSystem->AccessPathName(snap_path_mc.c_str()) == 0);
      if (!has_mc_snapshot && combinePeriod) {
        const std::string msg = "missing MC snapshot: " + snap_path_mc;
        printf("  %s\n", msg.c_str());
        throw std::runtime_error(msg);
      }

      // read score-eff
      std::vector<double> scores, effs; read_score_eff_file(score_path, scores, effs);
      if(scores.empty()) {
        const std::string msg = "missing score-eff: " + score_path;
        printf("  %s\n", msg.c_str());
        if (combinePeriod) throw std::runtime_error(msg);
        return -1;
      }

      // output ROOT file per-bin
      std::string out_root = out_dir + "/WP_" + outputLabel + ".root";
      TFile fout(out_root.c_str(), "RECREATE");
      if(fout.IsZombie()){ printf("  cannot create %s\n", out_root.c_str()); return -1; }
      TDirectory *dFits = fout.mkdir("Fits");
      TDirectory *dSigs = fout.mkdir("Graphs");

      WpMassModel model(options);

      double expected_signal_base = ExpectedWpSignal(options, inputs, ctx, use_spectrum_this_bin);

      FitWpMcSignal(options, model, has_mc_snapshot, snap_path_mc, label, fout, dFits);

      WpScanResult scan(scores);

      // 预取该 bin 全部事件的质量与分数，避免每个 score 阈值重复扫描树
      // 使用 ForeachSlot 收集每个 slot 的局部向量，减少锁开销，再合并并按分数降序一次排序
      auto events = ReadWpScoreEvents(df);
      printf("  [WP] %s: %zu events, %zu score points, prefit_sidebands=%d, save_score_fit_frames=%d\n",
             label.c_str(), events.size(), scores.size(), int(prefit_sidebands), int(save_score_fit_frames));
      WpScoreSample sample(model, mass_nbins);

      FitWpScoreScan(options, model, sample, scan, events, scores, effs, label,
                     use_spectrum_this_bin, expected_signal_base, dFits);

      const auto best = ScanAndWriteWpQA(options, ctx, model, scan, events, scores, effs,
                                         use_spectrum_this_bin, expected_signal_base,
                                         fout, dFits, dSigs, outputLabel);
      const double bestScore = best.bestScore;
      const double bestEff = best.bestEff;
      const double bestSig = best.bestSig;

      // upsert working point line to summary vector (preserve other bins)
      summary.upsert_wp_line(ctx.hasCen, ctx.hasPt, ctx.hasRad, ctx.hasCt,
                     ctx.cenmin, ctx.cenmax, ctx.ptmin, ctx.ptmax,
                     ctx.radmin, ctx.radmax, ctx.ctmin, ctx.ctmax,
                     bestScore, bestEff, bestSig);

	      return 1;
	  }

int ProcessWpContext(const WpConfiguration &options, WpInputs &inputs,
                     WpSummary &summary, const BinContext &ctx) {
  auto &mcClosureTest = options.mcClosureTest;

      if (mcClosureTest) {
        printf("[WP][MCClosure] %s -> score=0, efficiency=1\n", ctx.desc.c_str());
        summary.upsert_wp_line(ctx.hasCen, ctx.hasPt, ctx.hasRad, ctx.hasCt,
                       ctx.cenmin, ctx.cenmax, ctx.ptmin, ctx.ptmax,
                       ctx.radmin, ctx.radmax, ctx.ctmin, ctx.ctmax,
                       0.0, 1.0, 0.0);
        return 1;
      }
      const int status = ProcessWpBin(options, inputs, summary, ctx);
      if (status < 1) {
        throw std::runtime_error("Failed WP bin " + ctx.label + " (status " + std::to_string(status) + ")");
      }
      return status;
}

bool RunWpBins(const WpConfiguration &options, WpInputs &inputs, WpSummary &summary) {
  auto &mix_mode = options.mix_mode;
  auto &pt_bins = options.pt_bins;
  auto &rad_bins = options.rad_bins;
  auto &ct_bins = options.ct_bins;
  auto &ct_bins_single = options.ct_bins_single;
  auto &ct_bins_by_rad = options.ct_bins_by_rad;
  auto &cen_bins = options.cen_bins;
  auto &pt_bins_by_centrality = options.pt_bins_by_centrality;
  auto &pt_bins_single = options.pt_bins_single;
  auto &target_pt_range = options.target_pt_range;
  auto &target_rad_range = options.target_rad_range;
  auto &target_rad_ranges = options.target_rad_ranges;
  auto &target_ct_range = options.target_ct_range;
  auto &target_cen_range = options.target_cen_range;
  // iterate bins per mix_mode 语义
  bool did_any = false;
  if(mix_mode == "pt_ct"){
    for(size_t i_pt=0; i_pt+1<pt_bins.size(); ++i_pt){
      double ptmin = pt_bins[i_pt];
      double ptmax = pt_bins[i_pt+1];
      if(target_pt_range.size()==2){
        if( !(fabs(ptmin - target_pt_range[0])<1e-6 && fabs(ptmax - target_pt_range[1])<1e-6) ) continue;
      }
      if(i_pt >= ct_bins.size()) { throw std::runtime_error("ct_bins missing for pt index " + std::to_string(i_pt)); }
      const auto &ct_edges = ct_bins[i_pt];
      if(ct_edges.size() < 2) { throw std::runtime_error("ct_bins invalid for pt index " + std::to_string(i_pt)); }
      for(size_t i_ct=0; i_ct+1<ct_edges.size(); ++i_ct){
        double ctmin = ct_edges[i_ct];
        double ctmax = ct_edges[i_ct+1];
        if(target_ct_range.size()==2){
          if( !(fabs(ctmin - target_ct_range[0])<1e-6 && fabs(ctmax - target_ct_range[1])<1e-6) ) continue;
        }
        BinContext ctx; ctx.hasPt=true; ctx.hasCt=true; ctx.mode=0;
        ctx.ptmin=ptmin; ctx.ptmax=ptmax; ctx.ctmin=ctmin; ctx.ctmax=ctmax;
        ctx.label = make_label(false,true,false,true,0,0,ptmin,ptmax,0,0,ctmin,ctmax);
        ctx.desc  = make_desc(false,true,false,true,0,0,ptmin,ptmax,0,0,ctmin,ctmax);
        int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
        if (status < 1){
          printf("  failed processing pt %g-%g ct %g-%g with error type: %d \n", ptmin, ptmax, ctmin, ctmax, status);}
      }
    }
  } else if(mix_mode == "rad_ct"){
    auto matches_target_rad = [&](double radmin, double radmax) {
      if (!target_rad_ranges.empty()) {
        for (const auto &range : target_rad_ranges) {
          if (range.size() == 2 &&
              fabs(radmin - range[0]) < 1e-6 &&
              fabs(radmax - range[1]) < 1e-6) {
            return true;
          }
        }
        return false;
      }
      return target_rad_range.size() != 2 ||
             (fabs(radmin - target_rad_range[0]) < 1e-6 &&
              fabs(radmax - target_rad_range[1]) < 1e-6);
    };
    for(size_t i_rad=0; i_rad+1<rad_bins.size(); ++i_rad){
      double radmin = rad_bins[i_rad];
      double radmax = rad_bins[i_rad+1];
      if(!matches_target_rad(radmin, radmax)) continue;
      if(i_rad >= ct_bins_by_rad.size()) { throw std::runtime_error("ct_bins_by_rad missing for rad index " + std::to_string(i_rad)); }
      const auto &ct_edges = ct_bins_by_rad[i_rad];
      if(ct_edges.size() < 2) { throw std::runtime_error("ct_bins_by_rad invalid for rad index " + std::to_string(i_rad)); }
      for(size_t i_ct=0; i_ct+1<ct_edges.size(); ++i_ct){
        double ctmin = ct_edges[i_ct];
        double ctmax = ct_edges[i_ct+1];
        if(target_ct_range.size()==2){
          if( !(fabs(ctmin - target_ct_range[0])<1e-6 && fabs(ctmax - target_ct_range[1])<1e-6) ) continue;
        }
        BinContext ctx; ctx.hasRad=true; ctx.hasCt=true; ctx.hasPt=false; ctx.mode=5;
        ctx.radmin=radmin; ctx.radmax=radmax; ctx.ctmin=ctmin; ctx.ctmax=ctmax;
        ctx.label = make_label(false,false,true,true,0,0,0,0,radmin,radmax,ctmin,ctmax);
        ctx.desc  = make_desc(false,false,true,true,0,0,0,0,radmin,radmax,ctmin,ctmax);
        int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
        if (status < 1){
          printf("  failed processing DecayRadius %g-%g ct %g-%g with error type: %d \n", radmin, radmax, ctmin, ctmax, status);}
      }
    }
  } else if(mix_mode == "cen_pt"){
    if(cen_bins.size()<2){ printf("cen_pt mode requires cen_bins.\n"); }
    const auto &pt_by_cen = (!pt_bins_by_centrality.empty()) ? pt_bins_by_centrality : std::vector<std::vector<double>>{};
    for(size_t i_c=0; i_c+1<cen_bins.size(); ++i_c){
      double cenmin = cen_bins[i_c];
      double cenmax = cen_bins[i_c+1];
      if(target_cen_range.size()==2){
        if(cenmin + 1e-6 < target_cen_range[0] || cenmax - 1e-6 > target_cen_range[1]) continue;
      }
      std::vector<double> pt_edges;
      if(!pt_by_cen.empty()){
        if(i_c >= pt_by_cen.size()) { throw std::runtime_error("pt_bins_by_centrality missing for cen index " + std::to_string(i_c)); }
        pt_edges = pt_by_cen[i_c];
      } else {
        pt_edges = pt_bins;
      }
      if(pt_edges.size()<2){ throw std::runtime_error("pt bins missing for cen index " + std::to_string(i_c)); }
      for(size_t i_pt=0; i_pt+1<pt_edges.size(); ++i_pt){
        double ptmin = pt_edges[i_pt];
        double ptmax = pt_edges[i_pt+1];
        if(target_pt_range.size()==2){
          if( !(fabs(ptmin - target_pt_range[0])<1e-6 && fabs(ptmax - target_pt_range[1])<1e-6) ) continue;
        }
        BinContext ctx; ctx.hasCen=true; ctx.hasPt=true; ctx.hasCt=false; ctx.mode=3;
        ctx.cenmin=cenmin; ctx.cenmax=cenmax; ctx.ptmin=ptmin; ctx.ptmax=ptmax; ctx.ctmin=0; ctx.ctmax=0;
        ctx.label = make_label(true,true,false,false,cenmin,cenmax,ptmin,ptmax,0,0,0,0);
        ctx.desc  = make_desc(true,true,false,false,cenmin,cenmax,ptmin,ptmax,0,0,0,0);
        int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
        if (status < 1){
          printf("  failed processing cen %g-%g pt %g-%g with error type: %d \n", cenmin, cenmax, ptmin, ptmax, status);
        }
      }
    }
  } else if(mix_mode == "pt_ct_single"){
    if(target_pt_range.size()!=2 || target_ct_range.size()!=2){
      printf("pt_ct_single mode requires target_pt_range and target_ct_range (len=2).\n");
    } else {
      BinContext ctx; ctx.hasPt=true; ctx.hasCt=true; ctx.mode=4;
      ctx.ptmin=target_pt_range[0]; ctx.ptmax=target_pt_range[1];
      ctx.ctmin=target_ct_range[0]; ctx.ctmax=target_ct_range[1];
      ctx.label = make_label(false,true,false,true,0,0,ctx.ptmin,ctx.ptmax,0,0,ctx.ctmin,ctx.ctmax);
      ctx.desc  = make_desc(false,true,false,true,0,0,ctx.ptmin,ctx.ptmax,0,0,ctx.ctmin,ctx.ctmax);
      int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
      if (status < 1){ printf("  failed processing single pt-ct bin with error type: %d \n", status); }
    }
  } else if(mix_mode == "pt_single"){
    if(target_pt_range.size()==2){
      BinContext ctx; ctx.hasPt=true; ctx.hasCt=false; ctx.mode=1; ctx.ptmin=target_pt_range[0]; ctx.ptmax=target_pt_range[1];
      ctx.label = make_label(false,true,false,false,0,0,ctx.ptmin,ctx.ptmax,0,0,0,0);
      ctx.desc  = make_desc(false,true,false,false,0,0,ctx.ptmin,ctx.ptmax,0,0,0,0);
      int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
      if (status < 1){ printf("  failed processing pt %g-%g (pt-only) with error type: %d \n", ctx.ptmin, ctx.ptmax, status); }
    } else {
      const std::vector<double> &pt_edges = (pt_bins_single.size()>1) ? pt_bins_single : pt_bins;
      for(size_t i_pt=0; i_pt+1<pt_edges.size(); ++i_pt){
        double ptmin = pt_edges[i_pt];
        double ptmax = pt_edges[i_pt+1];
        BinContext ctx; ctx.hasPt=true; ctx.hasCt=false; ctx.mode=1; ctx.ptmin=ptmin; ctx.ptmax=ptmax;
        ctx.label = make_label(false,true,false,false,0,0,ptmin,ptmax,0,0,0,0);
        ctx.desc  = make_desc(false,true,false,false,0,0,ptmin,ptmax,0,0,0,0);
        int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
        if (status < 1){ printf("  failed processing pt %g-%g (pt-only) with error type: %d \n", ptmin, ptmax, status); }
      }
    }
  } else if(mix_mode == "ct_single"){
    // pt filter optional via target_pt_range (keeps label consistent if provided)
    auto run_ct_bin = [&](double ctmin, double ctmax){
      BinContext ctx; ctx.hasCt=true; ctx.hasPt = (target_pt_range.size()==2); ctx.mode=2;
      ctx.ctmin=ctmin; ctx.ctmax=ctmax;
      if(ctx.hasPt){ ctx.ptmin=target_pt_range[0]; ctx.ptmax=target_pt_range[1]; }
      ctx.label = make_label(false, ctx.hasPt, false, true, 0,0, ctx.ptmin, ctx.ptmax, 0,0, ctx.ctmin, ctx.ctmax);
      ctx.desc  = make_desc(false, ctx.hasPt, false, true, 0,0, ctx.ptmin, ctx.ptmax, 0,0, ctx.ctmin, ctx.ctmax);
      int status = ProcessWpContext(options, inputs, summary, ctx); did_any = true;
      if (status < 1){ printf("  failed processing ct %g-%g (ct-only) with error type: %d \n", ctx.ctmin, ctx.ctmax, status); }
    };

    const bool has_single_ct = (target_ct_range.size()==2);
    const bool has_list_ct = (ct_bins_single.size()>1);
    if(has_single_ct){
      run_ct_bin(target_ct_range[0], target_ct_range[1]);
    } else if(has_list_ct){
      for(size_t i_ct=0; i_ct+1<ct_bins_single.size(); ++i_ct){
        run_ct_bin(ct_bins_single[i_ct], ct_bins_single[i_ct+1]);
      }
    } else {
      printf("ct_single mode requires target_ct_range (len=2) or ct_bins_single edges.\n");
    }
  } else {
    printf("Unsupported mix_mode: %s\n", mix_mode.c_str());
  }

  return did_any;
}

static int ProcessWPImpl(const char *config_path, const char *mix_mode_override){
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); // suppress RooFit messages
  gStyle->SetOptStat(0); // disable stats boxes on plots
  // read and parse config
  if(!config_path || !*config_path){ printf("[ProcessWP] Config path is empty.\n"); return 2; }
  std::string cfg_text = read_file_to_string(config_path);
  if(cfg_text.empty()){ printf("Failed to read config: %s\n", config_path); return 2; }
  json raw_cfg;
  try { raw_cfg = json::parse(cfg_text); }
  catch(...) { printf("Invalid JSON config.\n"); return 2; }
  json cfg = ResolveWpConfig(raw_cfg);
  WpConfiguration options(raw_cfg, cfg, mix_mode_override);
  if(options.enable_mt) GeneralHelper::EnableImplicitMTWithPreferredThreads();
  WpInputs inputs(options);
  gSystem->mkdir(options.out_dir.c_str(), true);
  WpSummary summary(options);
  if(!RunWpBins(options, inputs, summary)){
    printf("No bins to process for current mix_mode.\n");
    return 1;
  }
  summary.Write();
  printf("ProcessWP finished. Outputs in %s\n", options.out_dir.c_str());
  return 0;
}
