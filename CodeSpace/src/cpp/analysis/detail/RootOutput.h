#pragma once

#include "Dependencies.h"
#include "SelectionTrials.h"
#include "ObjectNames.h"

namespace UnifiedAnalysis { namespace {

void WriteGroupOutput(TFile &fout,
                      const std::string &dirName,
                      TH1D *hRaw,
                      TH1D *hCorr,
                      TH1D *hBdtEff,
                      TH1D *hAcc,
                      TH1D *hAbso,
                      TH1D *hEventLoss,
                      TH1D *hEventSplitting,
                      TH1D *hSignalLoss,
                      TH1D *hFitSigma,
                      TH1D *hFitMean,
                      TH1D *hFitChi2,
                      TH1D *hPeriodEventWeights,
                      TH1D *hRawOverNevts,
                      TCanvas *cRawOverNevts,
                      TH1D *hSysSelection,
                      TH1D *hSysAbsorption,
                      TH1D *hSysBranching,
                      TH1D *hSysTotal,
                      TH1D *hFinalStat,
                      TGraphAsymmErrors *gFinalSys,
                      const std::vector<SysBinArtifacts> *sysArtifacts,
                      const std::vector<std::unique_ptr<RooPlot>> *fitFrames = nullptr,
                      const std::vector<std::unique_ptr<TCanvas>> *fitCanvases = nullptr,
                      const std::vector<std::unique_ptr<TF1>> *shapeFits = nullptr,
                      const std::vector<std::unique_ptr<TCanvas>> *shapeCanvases = nullptr,
                      TF1 *finalStdFit = nullptr,
                      const std::string &finalXAxisTitle = "",
                      const std::string &finalExtraText = "",
                      const PlotLabelConfig *finalLabelCfg = nullptr,
                      const std::string &finalIsMatter = "",
                      double finalNEvents = 0.0,
                      TH1D *tauPerPt = nullptr,
                      const std::vector<TH1D *> *absorptionVariants = nullptr,
                      const std::vector<std::string> *absorptionVariantLabels = nullptr) {
    // Keep the file content from other groups/modes and rewrite only this first-level group.
    if (fout.GetDirectory(dirName.c_str())) {
        fout.cd();
        fout.Delete((dirName + ";*").c_str());
    }
    TDirectory *dir = fout.GetDirectory(dirName.c_str());
    if (!dir) dir = fout.mkdir(dirName.c_str());
    if (!dir) throw std::runtime_error("Cannot create output directory: " + dirName);

    TDirectory *stdDir = dir->GetDirectory("std");
    if (!stdDir) stdDir = dir->mkdir("std");
    if (stdDir) {
        stdDir->cd();
        if (hRaw) hRaw->Write("h_raw_counts", TObject::kOverwrite);
        if (hCorr) hCorr->Write("h_corrected_counts", TObject::kOverwrite);
        if (hBdtEff) hBdtEff->Write("h_bdt_efficiency", TObject::kOverwrite);
        if (hAcc) hAcc->Write("h_acceptance", TObject::kOverwrite);
        if (hAbso) hAbso->Write("h_absorption", TObject::kOverwrite);
        if (hEventLoss) hEventLoss->Write("h_event_loss", TObject::kOverwrite);
        if (hEventSplitting) hEventSplitting->Write("h_event_splitting", TObject::kOverwrite);
        if (hSignalLoss) hSignalLoss->Write("h_signal_loss", TObject::kOverwrite);
        if (hFitSigma) hFitSigma->Write("h_fit_sigma", TObject::kOverwrite);
        if (hFitMean) hFitMean->Write("h_fit_mean", TObject::kOverwrite);
        if (hFitChi2) hFitChi2->Write("h_fit_chi2ndf", TObject::kOverwrite);
        if (hPeriodEventWeights) hPeriodEventWeights->Write("h_period_event_weights", TObject::kOverwrite);
        if (hRawOverNevts) hRawOverNevts->Write("h_raw_over_nevents", TObject::kOverwrite);
        if (cRawOverNevts) cRawOverNevts->Write("c_raw_over_nevents", TObject::kOverwrite);
        if (shapeFits) {
            for (const auto &fn : *shapeFits) {
                if (fn) fn->Write(fn->GetName(), TObject::kOverwrite);
            }
        }
        if (shapeCanvases) {
            for (const auto &cv : *shapeCanvases) {
                if (cv) cv->Write(cv->GetName(), TObject::kOverwrite);
            }
        }
        if (tauPerPt) tauPerPt->Write("tau_per_ptbin", TObject::kOverwrite);
    }

    if (fitFrames && !fitFrames->empty()) {
        TDirectory *fitDir = stdDir ? stdDir->GetDirectory("fit_frames") : nullptr;
        if (!fitDir && stdDir) fitDir = stdDir->mkdir("fit_frames");
        if (fitDir) {
            fitDir->cd();
            for (const auto &frame : *fitFrames) {
                if (frame) frame->Write(frame->GetName(), TObject::kOverwrite);
            }
        }
    }

    if (fitCanvases && !fitCanvases->empty()) {
        TDirectory *fitCanvasDir = stdDir ? stdDir->GetDirectory("fit_canvases") : nullptr;
        if (!fitCanvasDir && stdDir) fitCanvasDir = stdDir->mkdir("fit_canvases");
        if (fitCanvasDir) {
            fitCanvasDir->cd();
            for (const auto &canvas : *fitCanvases) {
                if (canvas) canvas->Write(canvas->GetName(), TObject::kOverwrite);
            }
        }
    }

    TDirectory *sysDir = dir->GetDirectory("sys");
    if (!sysDir) sysDir = dir->mkdir("sys");
    if (sysDir && sysArtifacts) {
        for (const auto &art : *sysArtifacts) {
            TDirectory *subDir = sysDir->GetDirectory(art.subBinName.c_str());
            if (!subDir) subDir = sysDir->mkdir(art.subBinName.c_str());
            if (!subDir) continue;
            subDir->cd();
            if (art.hCorrDist) art.hCorrDist->Write("h_corr_syst_dist", TObject::kOverwrite);
            if (art.hTrailBdtEff) art.hTrailBdtEff->Write("h_trail_bdt_eff", TObject::kOverwrite);
            if (art.hCorrVsAbso) art.hCorrVsAbso->Write("h_corr_vs_absorption_scale", TObject::kOverwrite);
            if (!art.trailFrames.empty()) {
                TDirectory *trailDir = subDir->GetDirectory("trails_FitFrames");
                if (!trailDir) trailDir = subDir->mkdir("trails_FitFrames");
                if (trailDir) {
                    trailDir->cd();
                    for (const auto &fr : art.trailFrames) {
                        if (fr) fr->Write(fr->GetName(), TObject::kOverwrite);
                    }
                }
            }
            // Ensure corr-dist canvas is stored directly under sys/subbin, not in trails_FitFrames.
            subDir->cd();
            if (art.cCorrDist) art.cCorrDist->Write(art.cCorrDist->GetName(), TObject::kOverwrite);
            if (art.cCorrVsAbso) art.cCorrVsAbso->Write(art.cCorrVsAbso->GetName(), TObject::kOverwrite);
        }
    }

    if (absorptionVariants && !absorptionVariants->empty()) {
        TDirectory *absDir = dir->GetDirectory("absorption_variations");
        if (!absDir) absDir = dir->mkdir("absorption_variations");
        if (absDir) {
            absDir->cd();
            for (size_t i = 0; i < absorptionVariants->size(); ++i) {
                TH1D *hVar = (*absorptionVariants)[i];
                if (!hVar) continue;
                std::string label = Form("var_%zu", i);
                if (absorptionVariantLabels && i < absorptionVariantLabels->size() && !(*absorptionVariantLabels)[i].empty()) {
                    label = (*absorptionVariantLabels)[i];
                }
                hVar->Write(("h_corrected_counts_absorption_" + SanitizeName(label)).c_str(), TObject::kOverwrite);
            }
        }
    }

    dir->cd();
    if (hFinalStat) hFinalStat->Write("h_final_spectrum_stat", TObject::kOverwrite);
    if (gFinalSys) gFinalSys->Write("g_final_spectrum_sys", TObject::kOverwrite);
    if (hSysSelection) hSysSelection->Write("h_sys_selection", TObject::kOverwrite);
    if (hSysAbsorption) hSysAbsorption->Write("h_sys_absorption", TObject::kOverwrite);
    if (hSysBranching) hSysBranching->Write("h_sys_branching_ratio", TObject::kOverwrite);
    if (hSysTotal) hSysTotal->Write("h_sys_total", TObject::kOverwrite);

    if (sysArtifacts) {
        auto cSys = MakeSystematicsDetailCanvas("c_sys_details", hSysSelection, hSysAbsorption, hSysBranching, hSysTotal, hFinalStat);
        if (cSys) {
            cSys->SetTitle(hSysTotal ? hSysTotal->GetTitle() : dirName.c_str());
            cSys->Write("c_sys_details", TObject::kOverwrite);
        }
    }
    auto cFinal = MakeFinalSpectrumCanvas("c_final_spectrum",
                                          hFinalStat,
                                          gFinalSys,
                                          finalStdFit,
                                          finalXAxisTitle,
                                          finalExtraText,
                                          finalLabelCfg ? *finalLabelCfg : PlotLabelConfig{},
                                          finalIsMatter,
                                          finalNEvents);
    const bool isExpCtFit = finalStdFit && std::string(finalStdFit->GetName()).rfind("f_exp_", 0) == 0;
    if (cFinal && isExpCtFit) {
        constexpr double kSpeedOfLightCmPerPsLocal = 0.0299792458;
        const double tauCm = finalStdFit->GetParameter(1);
        const double tauCmErr = finalStdFit->GetParError(1);
        const double tauPs = tauCm / kSpeedOfLightCmPerPsLocal;
        const double tauPsErr = tauCmErr / kSpeedOfLightCmPerPsLocal;
        const double chi2 = finalStdFit->GetChisquare();
        const int ndf = finalStdFit->GetNDF();
        const double fitProb = (ndf > 0) ? TMath::Prob(chi2, ndf) : 0.0;

        cFinal->cd();
        TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(42);
        latex.SetTextSize(0.035);
        latex.SetTextAlign(13);
        double y = 0.88;
        latex.DrawLatex(0.60, y, Form("#tau = %.1f #pm %.1f ps", tauPs, tauPsErr));
        y -= 0.05;
        latex.DrawLatex(0.60, y, Form("#chi^{2}/ndf = %.2f/%d", chi2, ndf));
        y -= 0.05;
        latex.DrawLatex(0.60, y, Form("Fit probability = %.3f", fitProb));
        cFinal->Modified();
        cFinal->Update();
    }
    if (cFinal) cFinal->Write("c_final_spectrum", TObject::kOverwrite);
}


void AppendCorrectionsCsv(const std::string &csvPath,
                          const std::string &mode,
                          const std::string &group,
                          const BinPlanItem &item,
                          const GeneralHelper::MassFitResult &fitRes,
                          const CorrectedCountsResult &corrRes,
                          double sysSelection,
                          double sysAbsorption,
                          double sysBranching,
                          double sysTotal) {
    const bool exists = std::filesystem::exists(csvPath);
    std::ofstream ofs(csvPath, std::ios::app);
    if (!ofs.is_open()) return;
    ofs << std::setprecision(12);

    if (!exists) {
        ofs << "mode,group,label,raw,raw_err,chi2_ndf,significance,corrected,corrected_err,";
        ofs << "bdt_efficiency,acceptance,absorption,event_loss,event_splitting,signal_loss,branching_ratio,delta_rapidity,matter_ratio,n_events,bin_width,";
        ofs << "syst_selection_abs,syst_absorption_abs,syst_branching_abs,syst_total_abs,";
        ofs << "syst_selection_ratio,syst_absorption_ratio,syst_branching_ratio,syst_total_ratio\n";
    }

    const double den = std::abs(corrRes.value);
    const auto ratio = [den](double v) { return den > 0.0 ? v / den : 0.0; };
    ofs << mode << ',' << group << ',' << item.label << ','
        << fitRes.signal << ',' << fitRes.signalErr << ','
        << fitRes.chi2Data << ',' << fitRes.significance << ','
        << corrRes.value << ',' << corrRes.error << ','
        << corrRes.bdtEfficiency << ','
        << corrRes.acceptance << ','
        << corrRes.absorption << ','
        << corrRes.eventLoss << ','
        << corrRes.eventSplitting << ','
        << corrRes.signalLoss << ','
        << corrRes.branchingRatio << ','
        << corrRes.deltaRapidity << ','
        << corrRes.matterRatio << ','
        << corrRes.nEvents << ','
        << corrRes.binWidth << ','
        << sysSelection << ','
        << sysAbsorption << ','
        << sysBranching << ','
        << sysTotal << ','
        << ratio(sysSelection) << ','
        << ratio(sysAbsorption) << ','
        << ratio(sysBranching) << ','
        << ratio(sysTotal) << '\n';
}

void AppendIntegratedYieldCsvRow(std::ofstream &ofs,
                                 double cenMin,
                                 double cenMax,
                                 double value,
                                 double statErr,
                                 double systExtrap,
                                 double systFitFunc,
                                 double systAbsorption,
                                 double systTrails,
                                 double systBranching,
                                 double systTotal) {
    const double den = std::abs(value);
    const auto ratio = [den](double v) { return den > 0.0 ? v / den : 0.0; };
    ofs << cenMin << ',' << cenMax << ','
        << value << ',' << statErr << ','
        << systExtrap << ',' << systFitFunc << ',' << systAbsorption << ','
        << systTrails << ',' << systBranching << ',' << systTotal << ','
        << ratio(statErr) << ','
        << ratio(systExtrap) << ',' << ratio(systFitFunc) << ',' << ratio(systAbsorption) << ','
        << ratio(systTrails) << ',' << ratio(systBranching) << ',' << ratio(systTotal) << '\n';
}

} // namespace
} // namespace UnifiedAnalysis
