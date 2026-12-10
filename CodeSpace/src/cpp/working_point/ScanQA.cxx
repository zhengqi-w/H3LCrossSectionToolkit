#include <h3l/working_point/WorkingPoint.h>
#include "FitReliability.h"

WpBestPoint ScanAndWriteWpQA(const WpConfiguration &options, const BinContext &ctx,
                            WpMassModel &model, WpScanResult &scan,
                            const WpScoreEvents &events,
                            const std::vector<double> &scores, const std::vector<double> &effs,
                            bool use_spectrum_this_bin, double expected_signal_base,
                            TFile &fout, TDirectory *dFits, TDirectory *dSigs,
                            const std::string &outputLabel) {
  auto &out_dir = options.out_dir;
  auto &mix_mode = options.mix_mode;
  auto &max_chi2_ndf = options.max_chi2_ndf;
  auto &yield_eff_range = options.yield_eff_range;
  auto &save_score_fit_frames = options.save_score_fit_frames;
  auto &sig_vals = scan.sig_vals;
  auto &sig_vals_2sigma = scan.sig_vals_2sigma;
  auto &sig_vals_4sigma = scan.sig_vals_4sigma;
  auto &chi2_ndf_vals = scan.chi2_ndf_vals;
  auto &s3_over_eff_vals = scan.s3_over_eff_vals;
  auto &s3_over_eff_vals_err = scan.s3_over_eff_vals_err;
  auto &B3_vals = scan.B3_vals;
  auto &B2_vals = scan.B2_vals;
  auto &B4_vals = scan.B4_vals;
  auto &mean_vals = scan.mean_vals;
  auto &sigma_vals = scan.sigma_vals;
  auto &mean_err_vals = scan.mean_err_vals;
  auto &sigma_err_vals = scan.sigma_err_vals;
      // significance vs score（仅包含通过 chi2/NDF 的点）+ band (2σ-4σ) + best point annotation
      std::vector<double> passScores; passScores.reserve(scores.size());
      std::vector<double> passEffs;   passEffs.reserve(scores.size());
      std::vector<double> passSig3;   passSig3.reserve(scores.size());
      std::vector<double> passSig2;   passSig2.reserve(scores.size());
      std::vector<double> passSig4;   passSig4.reserve(scores.size());
      std::vector<double> passS3OverEff;  passS3OverEff.reserve(scores.size());
      std::vector<double> passSig3Err; passSig3Err.reserve(scores.size());
      std::vector<int> passOrigIdx;   passOrigIdx.reserve(scores.size());
      std::vector<double> passMean; passMean.reserve(scores.size());
      std::vector<double> passSigma; passSigma.reserve(scores.size());
      std::vector<double> passMeanErr; passMeanErr.reserve(scores.size());
      std::vector<double> passSigmaErr; passSigmaErr.reserve(scores.size());
      for(size_t i=0;i<scores.size();++i){
        if(scan.valid[i] && sig_vals[i] >= 0.0 && std::isfinite(chi2_ndf_vals[i]) && chi2_ndf_vals[i] <= max_chi2_ndf){
          passScores.push_back(scores[i]);
          if(i < effs.size()) passEffs.push_back(effs[i]); else passEffs.push_back(0.0);
          passSig3.push_back(sig_vals[i]);
          passSig2.push_back(sig_vals_2sigma[i]);
          passSig4.push_back(sig_vals_4sigma[i]);
          passS3OverEff.push_back(s3_over_eff_vals[i]);
          passSig3Err.push_back(s3_over_eff_vals_err[i]);
          passOrigIdx.push_back((int)i);
          passMean.push_back(mean_vals[i]);
          passSigma.push_back(sigma_vals[i]);
          passMeanErr.push_back(mean_err_vals[i]);
          passSigmaErr.push_back(sigma_err_vals[i]);
        }
      }

      if(passScores.empty()) throw std::runtime_error("No reliable WP scan candidates pass the existing chi2 gate: "+outputLabel);
      // find best WP (max significance)
      int bestIdx = -1; double bestSig = -1.0; double bestScore = 0.0; double bestEff = 0.0;
      for(int i=0;i<(int)passSig3.size();++i){
        if(passSig3[i] >= 0.0 && passSig3[i] > bestSig){ bestSig = passSig3[i]; bestIdx = i; }
      }
      double bestS3OverEff = 0.0;
      if(bestIdx >= 0){
        bestScore = passScores[bestIdx];
        if((size_t)bestIdx < passEffs.size()) bestEff = passEffs[bestIdx];
        if((size_t)bestIdx < passS3OverEff.size()) bestS3OverEff = passS3OverEff[bestIdx];
      }
      std::vector<double> passEffErr(passEffs.size(), 0.0);
      for(size_t i=0; i<passEffs.size(); ++i){
        double nearestStep = std::numeric_limits<double>::infinity();
        for(size_t j=0; j<passEffs.size(); ++j){
          if(i == j) continue;
          const double step = std::fabs(passEffs[i] - passEffs[j]);
          if(step > 0.0 && std::isfinite(step)) nearestStep = std::min(nearestStep, step);
        }
        passEffErr[i] = std::isfinite(nearestStep) ? 0.5 * nearestStep : 0.0;
      }

      dSigs->cd();
      if(!passScores.empty()){
        // 3σ curve (× eff)
        TGraph grPass((int)passScores.size());
        for(int i=0;i<(int)passScores.size();++i) grPass.SetPoint(i, passScores[i], passSig3[i]);
        grPass.SetName("gr_significance_vs_score_3sigma");
        grPass.SetTitle((ctx.desc + ";BDT score;Expected significance (3#sigma) #times eff").c_str());
        grPass.SetLineWidth(2);
        grPass.SetLineColor(kBlack);
        grPass.Write();

        // band polygon（±1σ band：上边界用2σ窗口，下边界用4σ窗口）
        TGraph band;
        int npts_band = (int)passScores.size();
        for(int i=0;i<npts_band;++i) band.SetPoint(i, passScores[i], passSig2[i]);
        for(int i=0;i<npts_band;++i) band.SetPoint(npts_band + i, passScores[npts_band-1-i], passSig4[npts_band-1-i]);
        band.SetName("gr_significance_band_pm1sigma");
        band.SetFillColorAlpha(kAzure+1, 0.30);
        band.SetLineColor(kAzure+2);
        band.Write();

        // expected-significance (fit-based) will be computed after fitting h_s3overeff histogram below
        TGraph grSigEff((int)passEffs.size());
        for(int i=0;i<(int)passEffs.size();++i){ grSigEff.SetPoint(i, passEffs[i], passSig3[i]); }
        grSigEff.SetName("gr_significance_vs_efficiency");
        grSigEff.SetTitle((ctx.desc + ";BDT efficiency;Expected significance (3#sigma) #times eff").c_str());
        grSigEff.SetLineWidth(2);
        grSigEff.SetLineColor(kBlue+1);
        grSigEff.Write();
        TGraphErrors grMean((int)passEffs.size());
        TGraphErrors grSigma((int)passEffs.size());
        for(int i=0;i<(int)passEffs.size();++i){
          grMean.SetPoint(i, passEffs[i], passMean[i]);
          grMean.SetPointError(i, passEffErr[i], passMeanErr[i]);
          grSigma.SetPoint(i, passEffs[i], passSigma[i]);
          grSigma.SetPointError(i, passEffErr[i], passSigmaErr[i]);
        }
        grMean.SetName("gr_fit_mean_vs_efficiency");
        grMean.SetTitle((ctx.desc + ";BDT efficiency;Fitted mean (GeV/#it{c}^{2})").c_str());
        grMean.SetMarkerStyle(25);
        grMean.SetMarkerColor(kBlue+1);
        grMean.SetLineColor(kBlue+1);
        grMean.Write();
        grSigma.SetName("gr_fit_sigma_vs_efficiency");
        grSigma.SetTitle((ctx.desc + ";BDT efficiency;Fitted #sigma (GeV/#it{c}^{2})").c_str());
        grSigma.SetMarkerStyle(25);
        grSigma.SetMarkerColor(kRed+1);
        grSigma.SetLineColor(kRed+1);
        grSigma.Write();
        // ±1σ band for significance vs efficiency (upper: 2σ window, lower: 4σ window)
        TGraph bandEff;
        int npts_eff = (int)passEffs.size();
        for(int i=0;i<npts_eff;++i) bandEff.SetPoint(i, passEffs[i], passSig2[i]);
        for(int i=0;i<npts_eff;++i) bandEff.SetPoint(npts_eff + i, passEffs[npts_eff-1-i], passSig4[npts_eff-1-i]);
        bandEff.SetName("gr_significance_eff_band_pm1sigma");
        bandEff.SetTitle((ctx.desc + ";BDT efficiency;Expected significance (3#sigma) #times eff").c_str());
        bandEff.SetFillColorAlpha(kAzure+1, 0.30);
        bandEff.SetLineColor(kAzure+2);
        bandEff.Write();
        int nYieldBins = std::max<int>(1, (int)passEffs.size());
        double yieldXmin = (yield_eff_range.size()==2) ? yield_eff_range[0] : 0.0;
        double yieldXmax = (yield_eff_range.size()==2) ? yield_eff_range[1] : 1.0;
        TH1F hYieldEff("h_s3overeff_vs_efficiency", (ctx.desc + ";BDT efficiency;S(3#sigma) / #epsilon(#it{BDT})").c_str(), nYieldBins, yieldXmin, yieldXmax);
        hYieldEff.Sumw2();
        for(int i=0;i<(int)passEffs.size();++i){
          int bin = hYieldEff.FindBin(passEffs[i]);
          hYieldEff.SetBinContent(bin, passS3OverEff[i]);
          hYieldEff.SetBinError(bin, passSig3Err[i]);
        }
        hYieldEff.SetLineWidth(2);
        hYieldEff.SetLineColor(kMagenta+1);
        hYieldEff.SetMarkerStyle(20);
        hYieldEff.SetMarkerColor(kMagenta+1);
        // Always fit pol0 on S(3σ)/eff for display; use it when spectrum expected counts are disabled or unavailable.
        const bool use_bw_expected = (mix_mode == "cen_pt" && use_spectrum_this_bin && expected_signal_base > 0.0);
        std::unique_ptr<TF1> fpol0 = std::make_unique<TF1>("fpol0","pol0");
        hYieldEff.Fit(fpol0.get(), "QS"); // quiet, store result
        double fit_c0 = fpol0->GetParameter(0);
        double fit_c0_err = fpol0->GetParError(0);
        double fit_chi2 = fpol0->GetChisquare();
        double fit_ndf = fpol0->GetNDF();
        double fit_chi2ndf = (fit_ndf>0) ? (fit_chi2/fit_ndf) : -1.0;

        // draw fit/annotation on histogram and write it
        hYieldEff.Write();
        dSigs->cd();
        TPaveText *ptFit = new TPaveText(0.55,0.3,0.9,0.58,"NDC");
        ptFit->SetBorderSize(0); ptFit->SetFillStyle(0); ptFit->SetTextFont(42); ptFit->SetTextAlign(11);
        fpol0->SetLineColor(kRed+1);
        fpol0->SetLineWidth(2);
        fpol0->Write();
        if(!use_bw_expected){
          ptFit->AddText(Form("pol0 c0 = %.3f #pm %.3f", fit_c0, fit_c0_err));
          if(fit_chi2ndf>=0) ptFit->AddText(Form("#chi^{2}/ndf = %.2f", fit_chi2ndf));
          if(mix_mode == "cen_pt" && use_spectrum_this_bin && expected_signal_base <= 0.0){
            ptFit->AddText("BW unavailable: use pol0 expected S");
          }
        } else {
          ptFit->AddText(Form("pol0 c0 = %.3f #pm %.3f", fit_c0, fit_c0_err));
          if(fit_chi2ndf>=0) ptFit->AddText(Form("#chi^{2}/ndf = %.2f", fit_chi2ndf));
          ptFit->AddText(Form("Use BW expected S_{base} = %.3f", expected_signal_base));
          ptFit->AddText("Metric = S_{base}/#sqrt{S_{base}+N_{b}} #times #epsilon_{BDT}");
        }
        ptFit->Write();
        // compute expected significance per pass point
        std::vector<double> expSigVals(passScores.size(), 0.0);
        std::vector<double> expSigVals2(passScores.size(), 0.0);
        std::vector<double> expSigVals4(passScores.size(), 0.0);
        const double expected_signal_base_for_wp = std::max(0.0, use_bw_expected ? expected_signal_base : fit_c0);
        for(int i=0;i<(int)passScores.size();++i){
          double eff_val = passEffs[i];
          int orig_idx = (i < (int)passOrigIdx.size()) ? passOrigIdx[i] : -1;
          double B3_here = (orig_idx>=0) ? B3_vals[orig_idx] : 0.0;
          double B2_here = (orig_idx>=0) ? B2_vals[orig_idx] : 0.0;
          double B4_here = (orig_idx>=0) ? B4_vals[orig_idx] : 0.0;
          double expSig = (expected_signal_base_for_wp + B3_here>0)
                              ? eff_val * expected_signal_base_for_wp / sqrt(expected_signal_base_for_wp + B3_here)
                              : 0.0;
          double expSig2 = (expected_signal_base_for_wp + B2_here>0)
                               ? eff_val * expected_signal_base_for_wp / sqrt(expected_signal_base_for_wp + B2_here)
                               : 0.0;
          double expSig4 = (expected_signal_base_for_wp + B4_here>0)
                               ? eff_val * expected_signal_base_for_wp / sqrt(expected_signal_base_for_wp + B4_here)
                               : 0.0;
          expSigVals[i] = expSig;
          expSigVals2[i] = expSig2;
          expSigVals4[i] = expSig4;
        }
        for(int i=0;i<(int)passScores.size();++i){
          grPass.SetPoint(i, passScores[i], expSigVals[i]);
          grSigEff.SetPoint(i, passEffs[i], expSigVals[i]);
        }
        for(int i=0;i<npts_band;++i) band.SetPoint(i, passScores[i], expSigVals2[i]);
        for(int i=0;i<npts_band;++i) band.SetPoint(npts_band + i, passScores[npts_band-1-i], expSigVals4[npts_band-1-i]);
        for(int i=0;i<npts_eff;++i) bandEff.SetPoint(i, passEffs[i], expSigVals2[i]);
        for(int i=0;i<npts_eff;++i) bandEff.SetPoint(npts_eff + i, passEffs[npts_eff-1-i], expSigVals4[npts_eff-1-i]);
        grPass.SetTitle((ctx.desc + ";BDT score;Expected significance").c_str());
        grSigEff.SetTitle((ctx.desc + ";BDT efficiency;Expected significance").c_str());
        dSigs->cd();
        grPass.Write("gr_expected_significance_vs_score");
        grSigEff.Write("gr_expected_significance_vs_efficiency");
        // best point based on expected significance
        int bestExpIdx = -1; double bestExpSig = -1.0; double bestScoreExp = 0.0; double bestEffExp = 0.0;
        for(int i=0;i<(int)expSigVals.size();++i){
          int orig_idx = (i < (int)passOrigIdx.size()) ? passOrigIdx[i] : -1;
          if(expSigVals[i] >= 0.0 && orig_idx >= 0 && std::isfinite(chi2_ndf_vals[orig_idx]) && chi2_ndf_vals[orig_idx] <= max_chi2_ndf){
            if(expSigVals[i] > bestExpSig){ bestExpSig = expSigVals[i]; bestExpIdx = i; }
          }
        }
        if(bestExpIdx >= 0){
          bestScoreExp = passScores[bestExpIdx];
          bestEffExp = passEffs[bestExpIdx];
          bestScore = bestScoreExp;
          bestEff = bestEffExp;
          bestSig = bestExpSig;
          if((size_t)bestExpIdx < passS3OverEff.size()) bestS3OverEff = passS3OverEff[bestExpIdx];
        }
        TGraph grBest(1);
        grBest.SetPoint(0, bestScoreExp, bestExpSig);
        grBest.SetName("gr_best_point");
        grBest.SetTitle(Form("Best point (expected): score=%.3f, eff=%.3f, expSig=%.2f", bestScoreExp, bestEffExp, bestExpSig));
        grBest.SetMarkerStyle(29);
        grBest.SetMarkerSize(2.0);
        grBest.SetMarkerColor(kRed+1);
        grBest.Write();

        if(bestExpIdx < 0) throw std::runtime_error("No reliable finite expected-significance WP candidate: "+outputLabel);
        WpFitReliability::WriteDiagnostics(dSigs,"wp_selection_diagnostics",{{"score",bestScore},{"efficiency",bestEff},
          {"expected_significance",bestSig},{"original_score_index",passOrigIdx[bestExpIdx]},
          {"selected_scan",scan.fit_diagnostics[passOrigIdx[bestExpIdx]]}});
        if(save_score_fit_frames) MakeBestWpFitFrame(options, model, events, dFits, outputLabel, bestScore, bestEff, bestSig,scan,passOrigIdx[bestExpIdx]);
        fout.Close();

        // PDF rendering 仅在有通过点时绘制
        TCanvas c("c_sig","c_sig",900,650);
        c.SetLeftMargin(0.12); c.SetRightMargin(0.04); c.SetBottomMargin(0.12); c.SetTopMargin(0.08);
        c.SetGridx(0); c.SetGridy(0);
        band.SetTitle((ctx.desc + ";BDT score;Expected significance (3#sigma) #times eff").c_str());
        double yMaxScore = 0.0;
        for(double y : passSig2) yMaxScore = std::max(yMaxScore, y);
        for(double y : expSigVals) yMaxScore = std::max(yMaxScore, y);
        if(yMaxScore <= 0.0) yMaxScore = 1.0;
        band.SetMinimum(0.0);
        band.SetMaximum(1.15 * yMaxScore);
        band.Draw("AF");
        grPass.Draw("L");
        TGraph grBestDraw(1); grBestDraw.SetPoint(0, bestScore, bestSig);
        grBestDraw.SetMarkerStyle(29); grBestDraw.SetMarkerSize(2.0); grBestDraw.SetMarkerColor(kRed+1);
        grBestDraw.Draw("P");
        TLine lineWPScore(bestScore, 0.0, bestScore, 1.15 * yMaxScore);
        lineWPScore.SetLineStyle(2);
        lineWPScore.SetLineWidth(2);
        lineWPScore.SetLineColor(kRed+1);
        lineWPScore.Draw("SAME");
        // Legend
        TLegend leg(0.52,0.16,0.86,0.34);
        leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(42);
        leg.AddEntry(&grPass, "Expected significance", "l");
        leg.AddEntry(&band,  "#pm1#sigma band", "f");
        leg.AddEntry(&grBestDraw, "Best WP", "p");
        leg.AddEntry(&lineWPScore, "WP vertical line", "l");
        leg.Draw("SAME");
        // WP box
        auto ptWP = std::make_unique<TPaveText>(0.15, 0.16, 0.49, 0.34, "NDC");
        ptWP->SetFillStyle(0);
        ptWP->SetBorderSize(0);
        ptWP->SetTextFont(42);
        ptWP->SetTextAlign(11);
        ptWP->AddText(Form("WP score = %.3f", bestScore));
        ptWP->AddText(Form("#epsilon(#it{BDT}) = %.3f", bestEff));
        ptWP->AddText(Form("Expected significance = %.2f", bestSig));
        ptWP->Draw();
        c.Update();
        c.SaveAs((out_dir+"/sig_vs_score_"+outputLabel+".pdf").c_str());
        TCanvas cEff("c_sig_eff","c_sig_eff",900,650);
        cEff.SetLeftMargin(0.12); cEff.SetRightMargin(0.04); cEff.SetBottomMargin(0.12); cEff.SetTopMargin(0.08);
        cEff.SetGridx(0); cEff.SetGridy(0);
        double yMaxEff = 0.0;
        for(double y : passSig2) yMaxEff = std::max(yMaxEff, y);
        for(double y : expSigVals) yMaxEff = std::max(yMaxEff, y);
        if(yMaxEff <= 0.0) yMaxEff = 1.0;
        bandEff.SetMinimum(0.0);
        bandEff.SetMaximum(1.15 * yMaxEff);
        bandEff.Draw("AF");
        grSigEff.Draw("L");
        TGraph grBestEff(1); grBestEff.SetPoint(0, bestEff, bestSig);
        grBestEff.SetMarkerStyle(29); grBestEff.SetMarkerSize(2.0); grBestEff.SetMarkerColor(kRed+1);
        grBestEff.Draw("P");
        TLine lineWPEff(bestEff, 0.0, bestEff, 1.15 * yMaxEff);
        lineWPEff.SetLineStyle(2);
        lineWPEff.SetLineWidth(2);
        lineWPEff.SetLineColor(kRed+1);
        lineWPEff.Draw("SAME");
        TLegend legEff(0.52,0.16,0.86,0.34);
        legEff.SetBorderSize(0); legEff.SetFillStyle(0); legEff.SetTextFont(42);
        legEff.AddEntry(&grSigEff, "Expected significance", "l");
        legEff.AddEntry(&bandEff,  "#pm1#sigma band", "f");
        legEff.AddEntry(&grBestEff, "Best WP", "p");
        legEff.AddEntry(&lineWPEff, "WP vertical line", "l");
        legEff.Draw("SAME");
        auto ptEff = std::make_unique<TPaveText>(0.15, 0.16, 0.49, 0.34, "NDC");
        ptEff->SetFillStyle(0);
        ptEff->SetBorderSize(0);
        ptEff->SetTextFont(42);
        ptEff->SetTextAlign(11);
        ptEff->AddText(Form("WP score = %.3f", bestScore));
        ptEff->AddText(Form("#epsilon(#it{BDT}) = %.3f", bestEff));
        ptEff->AddText(Form("Expected significance = %.2f", bestSig));
        ptEff->Draw();
        cEff.Update();
        cEff.SaveAs((out_dir+"/sig_vs_eff_"+outputLabel+".pdf").c_str());
        TCanvas cShape("c_shape_scan","c_shape_scan",900,800);
        cShape.Divide(1,2,0.0,0.0);
        auto drawShapeGraph = [&](int pad, TGraphErrors &gr, const char *yTitle, Color_t color){
          cShape.cd(pad);
          gPad->SetLeftMargin(0.12);
          gPad->SetRightMargin(0.04);
          gPad->SetBottomMargin(pad == 2 ? 0.16 : 0.06);
          gPad->SetTopMargin(pad == 1 ? 0.08 : 0.03);
          gr.SetTitle("");
          gr.GetXaxis()->SetTitle(pad == 2 ? "BDT efficiency" : "");
          gr.GetYaxis()->SetTitle(yTitle);
          gr.GetYaxis()->SetTitleOffset(1.2);
          gr.SetMarkerStyle(25);
          gr.SetMarkerColor(color);
          gr.SetLineColor(color);
          gr.SetFillStyle(0);
          if(pad == 1){
            gr.SetMinimum(2.988);
            gr.SetMaximum(2.998);
          } else {
            gr.SetMinimum(1.2e-3);
            gr.SetMaximum(2.2e-3);
          }
          gr.Draw("AP");
          double ymin = gr.GetYaxis()->GetXmin();
          double ymax = gr.GetYaxis()->GetXmax();
          TLine *line = new TLine(bestEff, ymin, bestEff, ymax);
          line->SetLineColor(kRed+1);
          line->SetLineStyle(2);
          line->SetLineWidth(2);
          line->Draw("SAME");
          TPaveText *ptShape = new TPaveText(0.16, 0.76, 0.48, 0.9, "NDC");
          ptShape->SetBorderSize(0);
          ptShape->SetFillStyle(0);
          ptShape->SetTextFont(42);
          ptShape->SetTextAlign(11);
          if(pad == 1) ptShape->AddText(ctx.desc.c_str());
          ptShape->AddText(Form("Best #epsilon = %.3f", bestEff));
          ptShape->AddText("X err: half #Delta#epsilon scan");
          ptShape->AddText("Y err: fit parameter error");
          ptShape->Draw("SAME");
        };
        drawShapeGraph(1, grMean, "Fitted mean (GeV/#it{c}^{2})", kBlue+1);
        drawShapeGraph(2, grSigma, "Fitted #sigma (GeV/#it{c}^{2})", kRed+1);
        cShape.SaveAs((out_dir+"/mean_sigma_vs_efficiency_"+outputLabel+".pdf").c_str());
        TCanvas cYield("c_s3eff","c_s3eff",900,650);
        cYield.SetLeftMargin(0.12); cYield.SetRightMargin(0.04); cYield.SetBottomMargin(0.12); cYield.SetTopMargin(0.08);
        cYield.SetGridx(); cYield.SetGridy();
        double yMaxYieldContent = 0.0;
        for(int ib=1; ib<=hYieldEff.GetNbinsX(); ++ib){
          const double val = hYieldEff.GetBinContent(ib);
          if(std::isfinite(val) && val > yMaxYieldContent) yMaxYieldContent = val;
        }
        if(yMaxYieldContent <= 0.0) yMaxYieldContent = 1.0;
        hYieldEff.SetMinimum(0.0);
        hYieldEff.SetMaximum(1.25 * yMaxYieldContent);
        hYieldEff.Draw("PE");
        TGraph grBestYield(1); grBestYield.SetPoint(0, bestEff, bestS3OverEff);
        grBestYield.SetMarkerStyle(29); grBestYield.SetMarkerSize(2.0); grBestYield.SetMarkerColor(kRed+1);
        grBestYield.Draw("P");
        TLegend legYield(0.25, 0.15, 0.45, 0.3);
        legYield.SetBorderSize(0); legYield.SetFillStyle(0); legYield.SetTextFont(42);
        legYield.AddEntry(&hYieldEff, "S(3#sigma) / #epsilon", "lep");
        legYield.AddEntry(&grBestYield, "Best WP", "p");
        legYield.Draw("SAME");
        auto ptYield = std::make_unique<TPaveText>(0.45, 0.15, 0.9, 0.3, "NDC");
        ptYield->SetFillStyle(0);
        ptYield->SetBorderSize(0);
        ptYield->SetTextFont(42);
        ptYield->SetTextAlign(11);
        ptYield->AddText(Form("#epsilon(#it{BDT}) = %.3f", bestEff));
        ptYield->AddText(Form("S(3#sigma) / #epsilon = %.1f", bestS3OverEff));
        ptYield->Draw();
        cYield.Update();
        cYield.SaveAs((out_dir+"/s3overeff_vs_eff_"+outputLabel+".pdf").c_str());
      }

      return {bestScore, bestEff, bestSig};
}
