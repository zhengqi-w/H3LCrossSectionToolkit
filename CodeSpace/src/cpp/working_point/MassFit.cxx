#include <h3l/working_point/WorkingPoint.h>
#include "FitReliability.h"

WpMassModel::WpMassModel(const WpConfiguration &options)
    : mmin(options.mass_min), mmax(options.mass_max), m_global("m", "mass", mmin, mmax) {}

WpScanResult::WpScanResult(const std::vector<double> &scores)
    : sig_vals(scores.size(), 0.0),
      sig_vals_2sigma(scores.size(), 0.0),
      sig_vals_4sigma(scores.size(), 0.0),
      chi2_ndf_vals(scores.size(), 999.0),
      sideband_diff_vals(scores.size(), 999.0),
      s3_over_eff_vals(scores.size(), 0.0),
      s3_over_eff_vals_err(scores.size(), 0.0),
      S3_vals(scores.size(), 0.0),
      B3_vals(scores.size(), 0.0),
      B2_vals(scores.size(), 0.0),
      B4_vals(scores.size(), 0.0),
      mean_vals(scores.size(), 0.0),
      sigma_vals(scores.size(), 0.0),
      mean_err_vals(scores.size(), 0.0),
      sigma_err_vals(scores.size(), 0.0),
      valid(scores.size(), false), fit_diagnostics(scores.size()),
      valid_frames(scores.size()), fit_results(scores.size()) {}

WpScoreSample::WpScoreSample(WpMassModel &model, int mass_nbins)
    : global_vars(model.m_global),
      dataSetIncremental("dataSetIncremental", "dataSetIncremental", global_vars),
      hCum("hCum", "hCum", mass_nbins, model.mmin, model.mmax) {}

static double sideband_chi2ndf(TH1D &h, RooRealVar &mass, RooAbsPdf &pdf,
                               double lo1, double lo2, double hi1, double hi2) {
    double chi2 = 0.0;
    int nBins = 0;
    for(int ib=1; ib<=h.GetNbinsX(); ++ib){
      const double binLo = h.GetXaxis()->GetBinLowEdge(ib);
      const double binHi = h.GetXaxis()->GetBinUpEdge(ib);
      const bool inLo = (binLo >= lo1 && binHi <= lo2);
      const bool inHi = (binLo >= hi1 && binHi <= hi2);
      if(!(inLo || inHi)) continue;
      mass.setRange("sbChi2Bin", binLo, binHi);
      std::unique_ptr<RooAbsReal> integ(pdf.createIntegral(RooArgSet(mass), RooArgSet(mass), "sbChi2Bin"));
      const double pred = integ ? h.Integral() * integ->getVal() : 0.0;
      const double data = h.GetBinContent(ib);
      if(pred <= 0.0 && data <= 0.0) continue;
      chi2 += (data - pred) * (data - pred) / std::max(1.0, data);
      ++nBins;
    }
    return (nBins > 1) ? chi2 / double(nBins - 1) : 999.0;
}


struct WpSidebandResult {
    double c0{0.0}, c1{0.0}, chi2{999.0};
    bool reliable{false};
    nlohmann::json diagnostics;
};

static WpSidebandResult FitWpSideband(RooRealVar &mass, RooAbsData &data, TH1D &hist,
                                    int order, double seed0, double seed1,
                                    double lo1, double lo2, double hi1, double hi2,
                                    bool bestFrame = false) {
    const std::string suffix = std::to_string(order);
    const std::string prefix = bestFrame ? "_best_test" : "_test";
    RooRealVar c0(("c0"+prefix+suffix).c_str(), "Cheby linear coefficient", seed0, -10.0, 10.0);
    RooRealVar c1(("c1"+prefix+suffix).c_str(), "Cheby quadratic coefficient", seed1, -10.0, 10.0);
    RooArgList coefficients(c0);
    if (order == 2) coefficients.add(c1);
    const std::string name = std::string(bestFrame ? "bkg_best_test" : "bkg_test")+suffix;
    RooChebychev background(name.c_str(), name.c_str(), mass, coefficients);
    auto result = WpFitReliability::Fit(background, data, "wp_sideband", [&](bool recover) {
        if (!recover) return std::unique_ptr<RooFitResult>(background.fitTo(data, RooFit::Range("side_lo,side_hi"), RooFit::Save(true), RooFit::PrintLevel(-1)));
        WpFitReliability::PositiveCheby positive(mass, order, c0.getVal(), c1.getVal(), name+"_recovery");
        auto fit = std::unique_ptr<RooFitResult>(positive.pdf.fitTo(data, RooFit::Range("side_lo,side_hi"), RooFit::Save(true), RooFit::PrintLevel(-1),
            RooFit::Minimizer("Minuit2","migrad"), RooFit::Strategy(2), RooFit::Offset(true), RooFit::Hesse(true)));
        c0.setVal(positive.c0.getVal()); c1.setVal(order == 2 ? positive.c1.getVal() : 0.0);
        if (fit) { c0.setError(positive.c0.getPropagatedError(*fit)); if (order == 2) c1.setError(positive.c1.getError()); }
        return fit;
    }, [&]() { return std::unique_ptr<RooAbsReal>(background.createNLL(data, RooFit::Range("side_lo,side_hi"), RooFit::Offset(false))); },
       [&]() { return WpFitReliability::Background(order, c0.getVal(), c1.getVal()); });
    WpSidebandResult out;
    out.reliable = result.reliable(); out.diagnostics = result.diagnostics;
    out.diagnostics["seed_discarded"] = !out.reliable;
    if (out.reliable) { out.c0=c0.getVal(); out.c1=order == 2 ? c1.getVal() : 0.0;
        out.chi2=sideband_chi2ndf(hist,mass,background,lo1,lo2,hi1,hi2); }
    return out;
}

static WpFitReliability::Result FitWpDataModel(RooAbsPdf &pdf, RooAbsPdf &signal, RooRealVar &mass,
        RooRealVar &c0, RooRealVar &c1, RooRealVar &nsig, RooRealVar &nbkg, RooAbsData &data,
        int order, bool backgroundFrozen, const std::string &phase) {
    return WpFitReliability::Fit(pdf, data, phase, [&](bool recover) {
        if (!recover) return std::unique_ptr<RooFitResult>(pdf.fitTo(data, RooFit::Extended(true), RooFit::Save(true), RooFit::PrintLevel(-1)));
        if (backgroundFrozen) return std::unique_ptr<RooFitResult>(pdf.fitTo(data, RooFit::Extended(true), RooFit::Save(true), RooFit::PrintLevel(-1),
            RooFit::Minimizer("Minuit2","migrad"), RooFit::Strategy(2), RooFit::Offset(true), RooFit::Hesse(true)));
        WpFitReliability::PositiveCheby positive(mass, order, c0.getVal(), c1.getVal(), "wp_data_positive");
        RooAddPdf recovered("wp_data_recovered", "same-order positive signal+background", RooArgList(signal,positive.pdf), RooArgList(nsig,nbkg));
        auto fit = std::unique_ptr<RooFitResult>(recovered.fitTo(data, RooFit::Extended(true), RooFit::Save(true), RooFit::PrintLevel(-1),
            RooFit::Minimizer("Minuit2","migrad"), RooFit::Strategy(2), RooFit::Offset(true), RooFit::Hesse(true)));
        c0.setVal(positive.c0.getVal()); c1.setVal(order == 2 ? positive.c1.getVal() : 0.0);
        if (fit) { c0.setError(positive.c0.getPropagatedError(*fit)); if (order == 2) c1.setError(positive.c1.getError()); }
        return fit;
    }, [&]() { return std::unique_ptr<RooAbsReal>(pdf.createNLL(data, RooFit::Extended(true), RooFit::Offset(false))); },
       [&]() { return WpFitReliability::Background(order,c0.getVal(),c1.getVal()); });
}

void FitWpMcSignal(const WpConfiguration &options, WpMassModel &model,
                   bool has_mc_snapshot, const std::string &snap_path_mc,
                   const std::string &label, TFile &fout, TDirectory *dFits) {
  auto &tree_name_mc = options.tree_name_mc;
  auto &mass_nbins = options.mass_nbins;
  auto &min_entries_for_fit = options.min_entries_for_fit;
  auto &mmin = model.mmin;
  auto &mmax = model.mmax;
  auto &m_global = model.m_global;
  auto &init_mean = model.init_mean;
  auto &init_sigma = model.init_sigma;
  auto &tail_alphaL = model.tail_alphaL;
  auto &tail_nL = model.tail_nL;
  auto &tail_alphaR = model.tail_alphaR;
  auto &tail_nR = model.tail_nR;
      if(has_mc_snapshot){
        ROOT::RDataFrame df_mc(tree_name_mc.c_str(), snap_path_mc.c_str(), {"fMassH3L"});
        auto mcMasses = df_mc.Take<double>("fMassH3L");
        RooArgSet mc_vars(m_global);
        RooDataSet mcData("mcData","mcData", mc_vars);
        for(double mv : *mcMasses){
          if(mv < mmin || mv > mmax) continue;
          m_global.setVal(mv);
          mcData.add(mc_vars);
        }
        const size_t min_entries_mc = std::max<int>(20, min_entries_for_fit / 2);
        if(mcData.numEntries() >= min_entries_mc){
          RooRealVar mc_mean("mc_mean","mc_mean", init_mean, 2.985, 3.005);
          RooRealVar mc_sigma("mc_sigma","mc_sigma", init_sigma, 1.4e-3, 2.0e-3);
          RooRealVar mc_a1("mc_a1","mc_a1", tail_alphaL, 0.7, 5.0);
          RooRealVar mc_n1("mc_n1","mc_n1", tail_nL, 0.9, 15.0);
          RooRealVar mc_a2("mc_a2","mc_a2", tail_alphaR, 0.7, 5.0);
          RooRealVar mc_n2("mc_n2","mc_n2", tail_nR, 0.9, 15.0);
          RooCrystalBall mc_signal("mc_signal","mc_signal", m_global, mc_mean, mc_sigma, mc_a1, mc_n1, mc_a2, mc_n2);
          auto mcFit = WpFitReliability::Fit(mc_signal, mcData, "wp_mc", [&](bool recover) {
              if (!recover) return std::unique_ptr<RooFitResult>(mc_signal.fitTo(mcData, RooFit::Save(true), RooFit::PrintLevel(-1)));
              return std::unique_ptr<RooFitResult>(mc_signal.fitTo(mcData, RooFit::Save(true), RooFit::PrintLevel(-1),
                  RooFit::Minimizer("Minuit2","migrad"), RooFit::Strategy(2), RooFit::Offset(true), RooFit::Hesse(true)));
          }, [&]() { return std::unique_ptr<RooAbsReal>(mc_signal.createNLL(mcData,RooFit::Offset(false))); });
          model.mc_diagnostics = mcFit.diagnostics;
          WpFitReliability::WriteDiagnostics(dFits,"wp_mc_fit_diagnostics",model.mc_diagnostics);
          if (!mcFit.reliable()) throw std::runtime_error("Unreliable WP MC tail calibration: "+label+" "+model.mc_diagnostics.dump());
          auto mcRes = mcFit.fit;
          if(mcRes){
            tail_alphaL = mc_a1.getVal();
            tail_nL = mc_n1.getVal();
            tail_alphaR = mc_a2.getVal();
            tail_nR = mc_n2.getVal();
            init_mean = mc_mean.getVal();
            init_sigma = mc_sigma.getVal();
            RooPlot *mcFrame = m_global.frame(mass_nbins);
            mcData.plotOn(mcFrame, RooFit::Name("mc_data"));
            mc_signal.plotOn(mcFrame, RooFit::Name("mc_pdf"));
            TPaveText *ptMC = new TPaveText(0.14, 0.65, 0.45, 0.9, "NDC");
            ptMC->SetBorderSize(0); ptMC->SetFillStyle(0); ptMC->SetTextFont(42); ptMC->SetTextAlign(11);
            ptMC->AddText("MC DSCB fit");
            ptMC->AddText(Form("#alpha_{L}=%.2f n_{L}=%.2f", tail_alphaL, tail_nL));
            ptMC->AddText(Form("#alpha_{R}=%.2f n_{R}=%.2f", tail_alphaR, tail_nR));
            ptMC->AddText(Form("#mu=%.4f #sigma=%.4f", init_mean, init_sigma));
            mcFrame->addObject(ptMC);
            WpFitReliability::AddDiagnostics(*mcFrame,model.mc_diagnostics);
            dFits->cd();
            mcFrame->SetName("frame_mc_signal");
            mcFrame->Write();
            mcRes->Write("fit_result_mc_signal",TObject::kOverwrite);
            delete mcFrame;
            fout.cd();
          } else {
            throw std::runtime_error("WP MC fit failed: "+label);
          }
        } else {
          throw std::runtime_error("WP MC statistics too low for tail calibration: "+label);
        }
      } else {
        throw std::runtime_error("Missing WP MC snapshot for tail calibration: "+snap_path_mc);
      }

}

void FitWpScoreScan(const WpConfiguration &options, WpMassModel &model,
                    WpScoreSample &sample, WpScanResult &scan,
                    const WpScoreEvents &events, const std::vector<double> &scores,
                    const std::vector<double> &effs, const std::string &label,
                    bool use_spectrum_this_bin, double expected_signal_base,
                    TDirectory *dFits) {
  auto &mix_mode = options.mix_mode;
  auto &mass_nbins = options.mass_nbins;
  auto &side_low = options.side_low;
  auto &side_high = options.side_high;
  auto &min_entries_for_fit = options.min_entries_for_fit;
  auto &max_chi2_ndf = options.max_chi2_ndf;
  auto &aliceperformance = options.aliceperformance;
  auto &period_text = options.period_text;
  auto &additional_text = options.additional_text;
  auto &prefit_sidebands = options.prefit_sidebands;
  auto &save_score_fit_frames = options.save_score_fit_frames;
  auto &wp_progress_every = options.wp_progress_every;
  auto &background_order_auto = options.background_order_auto;
  auto &background_order = options.background_order;
  auto &background_order2_min_delta_chi2 = options.background_order2_min_delta_chi2;
  auto &mmin = model.mmin;
  auto &mmax = model.mmax;
  auto &m_global = model.m_global;
  auto &init_mean = model.init_mean;
  auto &init_sigma = model.init_sigma;
  auto &tail_alphaL = model.tail_alphaL;
  auto &tail_nL = model.tail_nL;
  auto &tail_alphaR = model.tail_alphaR;
  auto &tail_nR = model.tail_nR;
  auto &sig_vals = scan.sig_vals;
  auto &sig_vals_2sigma = scan.sig_vals_2sigma;
  auto &sig_vals_4sigma = scan.sig_vals_4sigma;
  auto &chi2_ndf_vals = scan.chi2_ndf_vals;
  auto &sideband_diff_vals = scan.sideband_diff_vals;
  auto &s3_over_eff_vals = scan.s3_over_eff_vals;
  auto &s3_over_eff_vals_err = scan.s3_over_eff_vals_err;
  auto &S3_vals = scan.S3_vals;
  auto &B3_vals = scan.B3_vals;
  auto &B2_vals = scan.B2_vals;
  auto &B4_vals = scan.B4_vals;
  auto &mean_vals = scan.mean_vals;
  auto &sigma_vals = scan.sigma_vals;
  auto &mean_err_vals = scan.mean_err_vals;
  auto &sigma_err_vals = scan.sigma_err_vals;
  auto &global_vars = sample.global_vars;
  auto &dataSetIncremental = sample.dataSetIncremental;
  auto &hCum = sample.hCum;
  size_t ptr_added = 0;
      // 为输出保持原始顺序，需要一个按分数降序的 index 数组
      std::vector<int> idx_scores(scores.size());
      for(size_t i=0;i<scores.size();++i) idx_scores[i]=static_cast<int>(i);
      std::sort(idx_scores.begin(), idx_scores.end(), [&](int a, int b){ return scores[a] > scores[b]; });
      // 拟合参数缓存（用于下一次拟合初值加速）
      bool have_prev_fit = false;
      double prev_c0 = 0.0;
      double prev_c1 = 0.0;
      double prev_nsig = 0.0;
      double prev_nbkg = 0.0;
      double prev_mean = init_mean;
      double prev_sigma = init_sigma;

      for(size_t ord=0; ord<idx_scores.size(); ++ord){
        if(ord == 0 || ((int)ord + 1) % wp_progress_every == 0 || ord + 1 == idx_scores.size()){
          printf("\r  [WP] %s score fits %zu/%zu", label.c_str(), ord + 1, idx_scores.size());
          fflush(stdout);
        }
        int original_index = idx_scores[ord];
        double sc = scores[original_index];
        // 追加新事件（score >= sc 且尚未添加）
        while(ptr_added < events.size() && events[ptr_added].first >= sc){
          double mv = events[ptr_added].second;
          if(mv >= mmin && mv <= mmax){
            m_global.setVal(mv);
            dataSetIncremental.add(global_vars);
            hCum.Fill(mv);
          }
          ++ptr_added;
        }
        size_t nPass = dataSetIncremental.numEntries();
        if(min_entries_for_fit > 0 && nPass < (size_t)min_entries_for_fit){ sig_vals[original_index]=0; chi2_ndf_vals[original_index]=999.0;  continue; }
        RooDataHist dataHistBinned("dataHistBinned", "dataHistBinned", RooArgList(m_global), &hCum);
        double lo1 = side_low.size()>0 ? side_low[0] : 2.96;
        double lo2 = side_low.size()>1 ? side_low[1] : 2.98;
        double hi1 = side_high.size()>0 ? side_high[0] : 3.005;
        double hi2 = side_high.size()>1 ? side_high[1] : 3.04;
        m_global.setRange("side_lo", lo1, lo2);
        m_global.setRange("side_hi", hi1, hi2);
        int selected_bkg_order = background_order_auto ? 1 : background_order;
        double selected_side_chi2 = 999.0;
        double selected_c0 = have_prev_fit ? prev_c0 : 0.0;
        double selected_c1 = have_prev_fit ? prev_c1 : 0.0;
        bool freeze_background = false;
        nlohmann::json sidebandDiagnostics = {{"enabled",prefit_sidebands},{"seed_discarded",false}};
        if(prefit_sidebands){
          auto first = FitWpSideband(m_global,dataHistBinned,hCum,1,have_prev_fit?prev_c0:0.0,0.0,lo1,lo2,hi1,hi2);
          sidebandDiagnostics["order1"] = first.diagnostics;
          selected_bkg_order=1; selected_side_chi2=first.chi2;
          selected_c0=first.c0; selected_c1=0.0; freeze_background=first.reliable;
          if(background_order_auto || background_order >= 2){
            auto second = FitWpSideband(m_global,dataHistBinned,hCum,2,have_prev_fit?prev_c0:selected_c0,have_prev_fit?prev_c1:0.0,lo1,lo2,hi1,hi2);
            sidebandDiagnostics["order2"] = second.diagnostics;
            const bool preferOrder2=(background_order>=2&&!background_order_auto) ||
                (std::isfinite(second.chi2)&&second.chi2+background_order2_min_delta_chi2<first.chi2&&std::fabs(second.c1)<9.5);
            if(second.reliable && preferOrder2){ selected_bkg_order=2;selected_side_chi2=second.chi2;
              selected_c0=second.c0;selected_c1=second.c1;freeze_background=true; }
            else if(background_order>=2&&!background_order_auto){selected_bkg_order=2;freeze_background=false;}
          }
          if(!freeze_background){ selected_c0=0.0;selected_c1=0.0;sidebandDiagnostics["seed_discarded"]=true;
            sidebandDiagnostics["fallback"]="uniform_positive_initialization_background_free"; }
        }
        // 构建此次拟合所需 PDF 变量（复用边带选择结果作为固定背景形状）
        RooRealVar c0("c0","c0", selected_c0, -10.0, 10.0);
        RooRealVar c1("c1","c1", selected_c1, -10.0, 10.0);
        RooArgList coeffs(c0);
        if(selected_bkg_order >= 2) coeffs.add(c1);
        RooChebychev bkg("bkg","bkg", m_global, coeffs);
        if(freeze_background){
          c0.setConstant(true);
          if(selected_bkg_order >= 2) c1.setConstant(true);
        }
        RooRealVar mean("mean","mean", have_prev_fit?prev_mean:init_mean, 2.985, 3.005);
        RooRealVar sigma("sigma","sigma", have_prev_fit?prev_sigma:init_sigma, 1.4e-3, 2.0e-3);
        RooRealVar a1("a1","a1", tail_alphaL);
        a1.setConstant(true);
        RooRealVar n1("n1","n1", tail_nL);
        n1.setConstant(true);
        RooRealVar a2("a2","a2", tail_alphaR);
        a2.setConstant(true);
        RooRealVar n2("n2","n2", tail_nR);
        n2.setConstant(true);
        RooCrystalBall signal("signal","dscb", m_global, mean, sigma, a1, n1, a2, n2);
        RooRealVar nsig("nsig","nsig", have_prev_fit?prev_nsig:0.5 * nPass, 0.0, 5*nPass);
        RooRealVar nbkg("nbkg","nbkg", have_prev_fit?prev_nbkg:0.5 * nPass, 0.0, 5*nPass + 10.0);
        RooAddPdf totalPdf("totalPdf","signal+bkg", RooArgList(signal, bkg), RooArgList(nsig, nbkg));
        auto fitted = FitWpDataModel(totalPdf,signal,m_global,c0,c1,nsig,nbkg,dataHistBinned,selected_bkg_order,freeze_background,"wp_scan");
        fitted.diagnostics["sideband_prefit"]=sidebandDiagnostics;
        fitted.diagnostics["score"]=sc; fitted.diagnostics["efficiency"]=effs[original_index];
        fitted.diagnostics["original_score_index"]=original_index;
        fitted.diagnostics["mc_tail_calibration"]=model.mc_diagnostics;
        scan.fit_diagnostics[original_index]=fitted.diagnostics;
        WpFitReliability::WriteDiagnostics(dFits,"wp_scan_fit_diagnostics_index_"+std::to_string(original_index),fitted.diagnostics);
        if(!fitted.reliable()){sig_vals[original_index]=-1.0;chi2_ndf_vals[original_index]=999.0;continue;}
        auto res=fitted.fit;
        scan.valid[original_index]=true;scan.fit_results[original_index]=res;
        // 缓存当前拟合参数用于下一次初值
        prev_c0 = c0.getVal();
        prev_c1 = c1.getVal();
        prev_mean = mean.getVal();
        prev_sigma = sigma.getVal();
        prev_nsig = nsig.getVal();
        prev_nbkg = nbkg.getVal();
        have_prev_fit = true;
        double chi2 = 0.0;
        int chi2Bins = 0;
        for(int ib=1; ib<=hCum.GetNbinsX(); ++ib){
          const double binLo = hCum.GetXaxis()->GetBinLowEdge(ib);
          const double binHi = hCum.GetXaxis()->GetBinUpEdge(ib);
          m_global.setRange("chi2BinRange", binLo, binHi);
          std::unique_ptr<RooAbsReal> intB(bkg.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "chi2BinRange"));
          std::unique_ptr<RooAbsReal> intS(signal.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "chi2BinRange"));
          const double pred = (intS ? nsig.getVal() * intS->getVal() : 0.0) +
                              (intB ? nbkg.getVal() * intB->getVal() : 0.0);
          const double data = hCum.GetBinContent(ib);
          if(pred <= 0.0 && data <= 0.0) continue;
          chi2 += (data - pred) * (data - pred) / std::max(1.0, data);
          ++chi2Bins;
        }
        const int nFitParams = 6;
        double chi2ndf = (chi2Bins > nFitParams) ? chi2 / double(chi2Bins - nFitParams) : 999.0;
        RooPlot *fitFrame = nullptr;
        {
          // The storage toggle must not change the scan fit/selection state.
          fitFrame = m_global.frame(mass_nbins);
          dataHistBinned.plotOn(fitFrame, RooFit::Name("data"));
          totalPdf.plotOn(fitFrame, RooFit::Name("pdf"));
          const double plotChi2 = fitFrame->chiSquare("pdf","data");
          if(std::isfinite(plotChi2)) chi2ndf = plotChi2;
          totalPdf.plotOn(fitFrame,
                            RooFit::Components("bkg"),
                            RooFit::LineStyle(kDashed),
                            RooFit::LineColor(kRed+1),
                            RooFit::Name("pdf_bkg"));
          totalPdf.plotOn(fitFrame,
                            RooFit::Components("signal"),
                            RooFit::LineStyle(kDotted),
                            RooFit::LineColor(kGreen+1),
                            RooFit::Name("pdf_sig"));
        }
        chi2_ndf_vals[original_index] = chi2ndf;
        mean_vals[original_index] = mean.getVal();
        sigma_vals[original_index] = sigma.getVal();
        mean_err_vals[original_index] = mean.getError();
        sigma_err_vals[original_index] = sigma.getError();
        double s_lo3 = mean.getVal() - 3.0 * sigma.getVal();
        double s_hi3 = mean.getVal() + 3.0 * sigma.getVal();
        m_global.setRange("sigwin3", s_lo3, s_hi3);
        std::unique_ptr<RooAbsReal> intBkg3(bkg.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "sigwin3"));
        std::unique_ptr<RooAbsReal> intSig3(signal.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "sigwin3"));
        double B3 = intBkg3 ? nbkg.getVal() * intBkg3->getVal() : 0.0;
        double S3 = intSig3 ? nsig.getVal() * intSig3->getVal() : 0.0;
        // store S3 and B3 for later expected-significance computation
        S3_vals[original_index] = S3;
        B3_vals[original_index] = B3;
        const bool use_spectrum_for_precurve =
            (mix_mode == "cen_pt" && use_spectrum_this_bin && expected_signal_base > 0.0);
        double Sfixed = use_spectrum_for_precurve ? expected_signal_base : S3;
        double S3_err = intSig3 ? nsig.getError() * intSig3->getVal() : 0.0;
        double base_signif3 = (Sfixed+B3>0) ? Sfixed/std::sqrt(Sfixed+B3) : 0.0;
        double eff_here = (original_index < (int)effs.size() ? effs[original_index] : 1.0);
        double signif3_val = eff_here * base_signif3;
        double signifi_org = (S3+B3>0) ? S3/std::sqrt(S3+B3) : 0.0;
        sig_vals[original_index] = signif3_val;
        s3_over_eff_vals[original_index] = (eff_here > 0.0) ? (S3 / eff_here) : 0.0;
        s3_over_eff_vals_err[original_index] = (eff_here > 0.0) ? (S3_err / eff_here) : 0.0;
        double s_lo2 = mean.getVal() - 2.0 * sigma.getVal();
        double s_hi2 = mean.getVal() + 2.0 * sigma.getVal();
        m_global.setRange("sigwin2", s_lo2, s_hi2);
        std::unique_ptr<RooAbsReal> intBkg2(bkg.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "sigwin2"));
        double B2 = intBkg2 ? nbkg.getVal() * intBkg2->getVal() : 0.0;
        double base_signif2 = (Sfixed+B2>0) ? Sfixed/std::sqrt(Sfixed+B2) : 0.0;
        sig_vals_2sigma[original_index] = eff_here * base_signif2;
        B2_vals[original_index] = B2;
        double s_lo4 = mean.getVal() - 4.0 * sigma.getVal();
        double s_hi4 = mean.getVal() + 4.0 * sigma.getVal();
        m_global.setRange("sigwin4", s_lo4, s_hi4);
        std::unique_ptr<RooAbsReal> intBkg4(bkg.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "sigwin4"));
        double B4 = intBkg4 ? nbkg.getVal() * intBkg4->getVal() : 0.0;
        double base_signif4 = (Sfixed+B4>0) ? Sfixed/std::sqrt(Sfixed+B4) : 0.0;
        sig_vals_4sigma[original_index] = eff_here * base_signif4;
        B4_vals[original_index] = B4;
        // 侧带逐点（逐 bin）绝对残差均值：|data_bin - pred_bin| 在 sidebands 上的均值
        int nSideBins = 0; double sumAbsDiff = 0.0; double sumData = 0.0;
        for(int ib=1; ib<=hCum.GetNbinsX(); ++ib){
          double binLo = hCum.GetXaxis()->GetBinLowEdge(ib);
          double binHi = hCum.GetXaxis()->GetBinUpEdge(ib);
          bool inLo = (binLo>= (side_low.size()>0?side_low[0]:2.96) && binHi<= (side_low.size()>1?side_low[1]:2.98));
          bool inHi = (binLo>= (side_high.size()>0?side_high[0]:3.005) && binHi<= (side_high.size()>1?side_high[1]:3.04));
          if(!(inLo || inHi)) continue;
          m_global.setRange("binRange", binLo, binHi);
          std::unique_ptr<RooAbsReal> intB(bkg.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "binRange"));
          double pred = intB ? nbkg.getVal() * intB->getVal() : 0.0;
          double data = hCum.GetBinContent(ib);
          sumAbsDiff += (data - pred);
          sumData += data;
          ++nSideBins;
        }
        double sideband_rel_diff = (nSideBins>0 && sumData>0.0) ? std::fabs(sumAbsDiff / sumData) : 999.0;
        sideband_diff_vals[original_index] = sideband_rel_diff;
        if(fitFrame){
          TPaveText *ptInfo = new TPaveText(0.14, 0.6, 0.42, 0.9, "NDC");
          ptInfo->SetBorderSize(0); ptInfo->SetFillStyle(0); ptInfo->SetTextFont(42); ptInfo->SetTextAlign(11);
          if (aliceperformance) ptInfo->AddText("ALICE Performance");
          else ptInfo->AddText(period_text.c_str());
          if(!additional_text.empty()) ptInfo->AddText(additional_text.c_str());
          if(mix_mode == "cen_pt") ptInfo->AddText(Form("S_{base}(BW) = %.1f", Sfixed));
          else ptInfo->AddText(Form("S_{base}(data) = %.1f", Sfixed));
          ptInfo->AddText(Form("S(3#sigma)=%.1f", S3));
          ptInfo->AddText(Form("B(3#sigma)=%.1f", B3));
          ptInfo->AddText(Form("S/#sqrt{(S+B)} = %.2f", signifi_org));
          ptInfo->AddText(Form("#chi^{2}/NDF=%.2f", chi2ndf));
          ptInfo->AddText(Form("Side #Delta_{abs}^{avg}=%.3f", sideband_rel_diff));
          ptInfo->AddText(Form("N_{s}/#sqrt{(N_{s}+N_{B})} #times #epsilon(#it{BDT}): %.2f", signif3_val));
          ptInfo->AddText((std::isfinite(chi2ndf) && chi2ndf <= max_chi2_ndf) ? "Fit PASS" : "Fit FAIL(excluded)" );
          fitFrame->addObject(ptInfo);
          TPaveText *ptPars = new TPaveText(0.632, 0.5, 0.932, 0.85, "NDC");
          ptPars->SetBorderSize(0); ptPars->SetFillStyle(0); ptPars->SetTextFont(42); ptPars->SetTextAlign(11);
          ptPars->AddText(Form("BDT score>%.3f #epsilon(#it{BDT})=%.3f", sc, eff_here));
          ptPars->AddText(Form("#mu=%.4f #sigma=%.4f", mean.getVal(), sigma.getVal()));
          ptPars->AddText(Form("a1=%.2f n1=%.2f a2=%.2f n2=%.2f", a1.getVal(), n1.getVal(), a2.getVal(), n2.getVal()));
          ptPars->AddText(Form("bkg order=%d, side #chi^{2}/NDF=%.2f", selected_bkg_order, selected_side_chi2));
          if(selected_bkg_order >= 2) ptPars->AddText(Form("c0=%.3f c1=%.3f", c0.getVal(), c1.getVal()));
          else ptPars->AddText(Form("c0=%.3f", c0.getVal()));
          ptPars->AddText(Form("nsig_{fac}=%.1f nbkg_{fac}=%.1f", nsig.getVal(), nbkg.getVal()));
          fitFrame->addObject(ptPars);
          dFits->cd();
          fitFrame->SetName(Form("frame_score_%0.3f", sc));
          WpFitReliability::AddDiagnostics(*fitFrame,fitted.diagnostics);
          if(save_score_fit_frames) fitFrame->Write();
          scan.valid_frames[original_index]=std::shared_ptr<RooPlot>(dynamic_cast<RooPlot *>(fitFrame->Clone()));
          if (scan.valid_frames[original_index]) scan.valid_frames[original_index]->SetDirectory(nullptr);
          delete fitFrame;
        }
        if(chi2ndf > max_chi2_ndf){ sig_vals[original_index] = -1.0; }
      }
      printf("\n");
      // 原循环已替换为增量式构建与拟合

}

void MakeBestWpFitFrame(const WpConfiguration &options, WpMassModel &model,
                        const WpScoreEvents &events, TDirectory *dFits,
                        const std::string &outputLabel,
                        double scoreForFit, double effForFit, double sigForFit,
                        const WpScanResult &scan, int selectedOriginalIndex) {
  auto &out_dir = options.out_dir;
  auto &mass_nbins = options.mass_nbins;
  auto &side_low = options.side_low;
  auto &side_high = options.side_high;
  auto &aliceperformance = options.aliceperformance;
  auto &period_text = options.period_text;
  auto &additional_text = options.additional_text;
  auto &prefit_sidebands = options.prefit_sidebands;
  auto &background_order_auto = options.background_order_auto;
  auto &background_order = options.background_order;
  auto &background_order2_min_delta_chi2 = options.background_order2_min_delta_chi2;
  auto &mmin = model.mmin;
  auto &mmax = model.mmax;
  auto &m_global = model.m_global;
  auto &init_mean = model.init_mean;
  auto &init_sigma = model.init_sigma;
  auto &tail_alphaL = model.tail_alphaL;
  auto &tail_nL = model.tail_nL;
  auto &tail_alphaR = model.tail_alphaR;
  auto &tail_nR = model.tail_nR;

          if(selectedOriginalIndex<0 || static_cast<size_t>(selectedOriginalIndex)>=scan.valid.size() ||
             !scan.valid[selectedOriginalIndex] || !scan.valid_frames[selectedOriginalIndex] || !scan.fit_results[selectedOriginalIndex])
              throw std::runtime_error("Best WP has no reliable selected scan state");
          auto persistScan = [&]() {
            dFits->cd();
            auto selected=std::unique_ptr<RooPlot>(dynamic_cast<RooPlot *>(scan.valid_frames[selectedOriginalIndex]->Clone("frame_selected_scan_score")));
            selected->SetDirectory(nullptr);
            selected->Write("frame_selected_scan_score",TObject::kOverwrite);
            scan.fit_results[selectedOriginalIndex]->Write("fit_result_selected_scan",TObject::kOverwrite);
          };
          persistScan();
          auto fallbackToScan = [&](nlohmann::json attempted) {
            auto saved=std::unique_ptr<RooPlot>(dynamic_cast<RooPlot *>(scan.valid_frames[selectedOriginalIndex]->Clone("frame_best_score")));
            saved->SetDirectory(nullptr);
            nlohmann::json diagnostics=scan.fit_diagnostics[selectedOriginalIndex];
            diagnostics["source"]="selected_scan_fallback";diagnostics["best_refit_attempt"]=attempted;
            diagnostics["score"]=scoreForFit;diagnostics["efficiency"]=effForFit;
            WpFitReliability::AddDiagnostics(*saved,diagnostics);
            dFits->cd();saved->Write("frame_best_score",TObject::kOverwrite);
            scan.fit_results[selectedOriginalIndex]->Write("fit_result_best_score",TObject::kOverwrite);
            WpFitReliability::WriteDiagnostics(dFits,"wp_best_fit_diagnostics",diagnostics);
            TCanvas canvas("c_bestfit","c_bestfit",900,650);saved->Draw();
            canvas.SaveAs((out_dir+"/best_fit_"+outputLabel+".pdf").c_str());
          };
          RooArgSet bestVars(m_global);
          RooDataSet bestData("bestData", "bestData", bestVars);
          TH1D hBest("hBest", "hBest", mass_nbins, mmin, mmax);
          for(const auto &ev : events){
            if(ev.first < scoreForFit) break;
            const double mv = ev.second;
            if(mv < mmin || mv > mmax) continue;
            m_global.setVal(mv);
            bestData.add(bestVars);
            hBest.Fill(mv);
          }
          if(bestData.numEntries() <= 0){fallbackToScan({{"reason","empty_best_refit_sample"}});return;}
          const double bestLo1 = side_low.size()>0 ? side_low[0] : 2.96;
          const double bestLo2 = side_low.size()>1 ? side_low[1] : 2.98;
          const double bestHi1 = side_high.size()>0 ? side_high[0] : 3.005;
          const double bestHi2 = side_high.size()>1 ? side_high[1] : 3.04;
          m_global.setRange("side_lo", bestLo1, bestLo2);
          m_global.setRange("side_hi", bestHi1, bestHi2);
          int selectedBestOrder = background_order_auto ? 1 : background_order;
          double selectedBestSideChi2 = 999.0;
          double selectedBestC0 = 0.0;
          double selectedBestC1 = 0.0;
          nlohmann::json bestSideDiagnostics={{"enabled",prefit_sidebands}};
          if(prefit_sidebands){
            auto first=FitWpSideband(m_global,bestData,hBest,1,0.0,0.0,bestLo1,bestLo2,bestHi1,bestHi2,true);
            bestSideDiagnostics["order1"]=first.diagnostics;
            selectedBestOrder=1;selectedBestSideChi2=first.chi2;selectedBestC0=first.c0;
            bool validSide=first.reliable;
            if(background_order_auto || background_order>=2){
              auto second=FitWpSideband(m_global,bestData,hBest,2,selectedBestC0,0.0,bestLo1,bestLo2,bestHi1,bestHi2,true);
              bestSideDiagnostics["order2"]=second.diagnostics;
              const bool prefer=(background_order>=2&&!background_order_auto) ||
                  (std::isfinite(second.chi2)&&second.chi2+background_order2_min_delta_chi2<first.chi2&&std::fabs(second.c1)<9.5);
              if(second.reliable&&prefer){selectedBestOrder=2;selectedBestSideChi2=second.chi2;
                selectedBestC0=second.c0;selectedBestC1=second.c1;validSide=true;}
              else if(background_order>=2&&!background_order_auto) validSide=false;
            }
            if(!validSide){bestSideDiagnostics["seed_discarded"]=true;fallbackToScan(bestSideDiagnostics);return;}
          }
          RooRealVar c0Best("c0_best","c0_best", selectedBestC0, -10.0, 10.0);
          RooRealVar c1Best("c1_best","c1_best", selectedBestC1, -10.0, 10.0);
          RooArgList coeffsBest(c0Best);
          if(selectedBestOrder >= 2) coeffsBest.add(c1Best);
          RooChebychev bkgBest("bkg_best","bkg_best", m_global, coeffsBest);
          if(prefit_sidebands){
            c0Best.setConstant(true);
            if(selectedBestOrder >= 2) c1Best.setConstant(true);
          }
          RooRealVar meanBest("mean_best","mean_best", init_mean, 2.985, 3.005);
          RooRealVar sigmaBest("sigma_best","sigma_best", init_sigma, 1.4e-3, 2.0e-3);
          RooRealVar a1Best("a1_best","a1_best", tail_alphaL); a1Best.setConstant(true);
          RooRealVar n1Best("n1_best","n1_best", tail_nL); n1Best.setConstant(true);
          RooRealVar a2Best("a2_best","a2_best", tail_alphaR); a2Best.setConstant(true);
          RooRealVar n2Best("n2_best","n2_best", tail_nR); n2Best.setConstant(true);
          RooCrystalBall sigBest("signal_best","signal_best", m_global, meanBest, sigmaBest, a1Best, n1Best, a2Best, n2Best);
          RooRealVar nsigBest("nsig_best","nsig_best", 0.5 * bestData.numEntries(), 0.0, 5.0 * bestData.numEntries());
          RooRealVar nbkgBest("nbkg_best","nbkg_best", 0.5 * bestData.numEntries(), 0.0, 5.0 * bestData.numEntries() + 10.0);
          RooAddPdf pdfBest("pdf_best","signal+bkg best", RooArgList(sigBest, bkgBest), RooArgList(nsigBest, nbkgBest));
          auto bestFit=FitWpDataModel(pdfBest,sigBest,m_global,c0Best,c1Best,nsigBest,nbkgBest,bestData,selectedBestOrder,prefit_sidebands,"wp_best_refit");
          bestFit.diagnostics["sideband_prefit"]=bestSideDiagnostics;
          bestFit.diagnostics["source"]="reliable_unbinned_best_refit";
          bestFit.diagnostics["original_score_index"]=selectedOriginalIndex;
          bestFit.diagnostics["score"]=scoreForFit;bestFit.diagnostics["efficiency"]=effForFit;
          bestFit.diagnostics["mc_tail_calibration"]=model.mc_diagnostics;
          if(!bestFit.reliable()){fallbackToScan(bestFit.diagnostics);return;}
          auto fitBest=bestFit.fit;
          RooPlot *frBest = m_global.frame(mass_nbins);
          bestData.plotOn(frBest, RooFit::Name("data"));
          pdfBest.plotOn(frBest, RooFit::Name("pdf"));
          const double bestChi2 = frBest->chiSquare("pdf", "data");
          pdfBest.plotOn(frBest, RooFit::Components("bkg_best"), RooFit::LineStyle(kDashed),
                         RooFit::LineColor(kRed+1), RooFit::Name("pdf_bkg"));
          pdfBest.plotOn(frBest, RooFit::Components("signal_best"), RooFit::LineStyle(kDotted),
                         RooFit::LineColor(kGreen+1), RooFit::Name("pdf_sig"));
          const double sLo3 = meanBest.getVal() - 3.0 * sigmaBest.getVal();
          const double sHi3 = meanBest.getVal() + 3.0 * sigmaBest.getVal();
          m_global.setRange("best_sigwin3", sLo3, sHi3);
          std::unique_ptr<RooAbsReal> intBBest(bkgBest.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "best_sigwin3"));
          std::unique_ptr<RooAbsReal> intSBest(sigBest.createIntegral(RooArgSet(m_global), RooArgSet(m_global), "best_sigwin3"));
          const double b3Best = intBBest ? nbkgBest.getVal() * intBBest->getVal() : 0.0;
          const double s3Best = intSBest ? nsigBest.getVal() * intSBest->getVal() : 0.0;
          TPaveText *ptBest = new TPaveText(0.14, 0.58, 0.47, 0.9, "NDC");
          ptBest->SetBorderSize(0); ptBest->SetFillStyle(0); ptBest->SetTextFont(42); ptBest->SetTextAlign(11);
          if(aliceperformance) ptBest->AddText("ALICE Performance");
          else ptBest->AddText(period_text.c_str());
          if(!additional_text.empty()) ptBest->AddText(additional_text.c_str());
          ptBest->AddText(Form("Best WP score = %.3f", scoreForFit));
          ptBest->AddText(Form("#epsilon(#it{BDT}) = %.3f", effForFit));
          ptBest->AddText(Form("Expected significance = %.2f", sigForFit));
          ptBest->AddText(Form("S(3#sigma)=%.1f, B(3#sigma)=%.1f", s3Best, b3Best));
          ptBest->AddText(Form("#chi^{2}/NDF = %.2f", bestChi2));
          ptBest->AddText(Form("bkg order=%d, side #chi^{2}/NDF=%.2f", selectedBestOrder, selectedBestSideChi2));
          ptBest->AddText(Form("#mu=%.4f, #sigma=%.4f", meanBest.getVal(), sigmaBest.getVal()));
          frBest->addObject(ptBest);
          WpFitReliability::AddDiagnostics(*frBest,bestFit.diagnostics);
          WpFitReliability::WriteDiagnostics(dFits,"wp_best_fit_diagnostics",bestFit.diagnostics);
          dFits->cd();
          frBest->SetName("frame_best_score");
          frBest->Write();
          fitBest->Write("fit_result_best_score",TObject::kOverwrite);
          TCanvas cbest("c_bestfit","c_bestfit",900,650);
          cbest.SetLeftMargin(0.12); cbest.SetRightMargin(0.04); cbest.SetBottomMargin(0.12); cbest.SetTopMargin(0.08);
          frBest->Draw();
          cbest.SaveAs((out_dir+"/best_fit_"+outputLabel+".pdf").c_str());
          delete frBest;
        }
