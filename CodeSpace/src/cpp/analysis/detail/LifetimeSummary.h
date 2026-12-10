#pragma once

#include "Dependencies.h"
#include "RunState.h"

namespace UnifiedAnalysis { namespace {

void WriteLifetimeSummary(const SpectrumRunContext &context, SpectrumRunState &state) {
    const auto &cfg = context.cfg;
    const auto &runCfg = context.runCfg;
    const auto &corrCfg = context.corrCfg;
    const auto &modeName = context.modeName;
    const auto &outputDir = context.outputDir;
    const auto &csvPath = context.csvPath;
    const auto &integratedYieldCsvPath = context.integratedYieldCsvPath;
    const auto &captureOnly = context.captureOnly;
    const auto &frozenAbsorptionFile = context.frozenAbsorptionFile;
    const auto &frozenAbsorptionGroups = context.frozenAbsorptionGroups;
    const auto &isSpectrumMode = context.isSpectrumMode;
    const auto &isLifetimeMode = context.isLifetimeMode;
    const auto &applyBrSystematic = context.applyBrSystematic;
    const auto &periodTag = context.periodTag;
    auto &fout = context.fout;
    auto *ratioCapture = context.ratioCapture;
    auto &ptCtAccCache = state.ptCtAccCache;
    auto &radCtAccCache = state.radCtAccCache;
    auto &ptCtAbsoCache = state.ptCtAbsoCache;
    auto &radCtAbsoCache = state.radCtAbsoCache;
    auto &spectrumAccCache = state.spectrumAccCache;
    auto &spectrumEvtSigLossCache = state.spectrumEvtSigLossCache;
    auto &rdfCache = state.rdfCache;
    auto &onTheFlyQaColumns = state.onTheFlyQaColumns;
    auto &onTheFlyAccumulator = state.onTheFlyAccumulator;
    auto &trailLog = state.trailLog;
    auto &hTauPerPt = state.hTauPerPt;
    auto &hTauPerRad = state.hTauPerRad;
    auto &hExpChi2NdfPerPt = state.hExpChi2NdfPerPt;
    auto &hExpChi2NdfPerRad = state.hExpChi2NdfPerRad;
    auto &integralSummaryRows = state.integralSummaryRows;
    auto &integralFitParameterRows = state.integralFitParameterRows;
    auto &totalRawOverNevts = state.totalRawOverNevts;
    auto &totalEventsOverNevts = state.totalEventsOverNevts;
    auto &totalRawErr2OverNevts = state.totalRawErr2OverNevts;
    if (modeName == "pt_ct" && hTauPerPt) {
        fout.cd();
        hTauPerPt->Write("tau_per_ptbin", TObject::kOverwrite);
        auto cTau = std::make_unique<TCanvas>("c_tau_per_ptbin", "c_tau_per_ptbin", 960, 720);
        cTau->SetLeftMargin(0.14);
        cTau->SetBottomMargin(0.12);
        cTau->SetTicks(1, 1);
        cTau->SetGridy(true);
        hTauPerPt->SetMarkerStyle(20);
        hTauPerPt->SetMarkerColor(kBlack);
        hTauPerPt->SetLineColor(kBlack);
        hTauPerPt->Draw("E1");
        cTau->Write("c_tau_per_ptbin", TObject::kOverwrite);
    }

    if (modeName == "pt_ct" && hExpChi2NdfPerPt) {
        fout.cd();
        hExpChi2NdfPerPt->Write("exp_chi2ndf_per_ptbin", TObject::kOverwrite);
        auto cChi2 = std::make_unique<TCanvas>("c_exp_chi2ndf_per_ptbin", "c_exp_chi2ndf_per_ptbin", 960, 720);
        cChi2->SetLeftMargin(0.14);
        cChi2->SetBottomMargin(0.12);
        cChi2->SetTicks(1, 1);
        cChi2->SetGridy(true);
        hExpChi2NdfPerPt->SetLineColor(kBlack);
        hExpChi2NdfPerPt->SetLineWidth(2);
        hExpChi2NdfPerPt->SetMinimum(0.0);
        const double ymax = hExpChi2NdfPerPt->GetMaximum();
        hExpChi2NdfPerPt->SetMaximum(ymax > 0.0 ? ymax * 1.25 : 1.0);
        hExpChi2NdfPerPt->Draw("Hist");
        cChi2->Write("c_exp_chi2ndf_per_ptbin", TObject::kOverwrite);
    }

    if (modeName == "rad_ct" && hTauPerRad) {
        fout.cd();
        hTauPerRad->Write("tau_per_radbin", TObject::kOverwrite);
        auto cTau = std::make_unique<TCanvas>("c_tau_per_radbin", "c_tau_per_radbin", 960, 720);
        cTau->SetLeftMargin(0.14);
        cTau->SetBottomMargin(0.12);
        cTau->SetTicks(1, 1);
        cTau->SetGridy(true);
        hTauPerRad->SetMarkerStyle(20);
        hTauPerRad->SetMarkerColor(kBlack);
        hTauPerRad->SetLineColor(kBlack);
        hTauPerRad->Draw("E1");
        cTau->Write("c_tau_per_radbin", TObject::kOverwrite);
    }

    if (modeName == "rad_ct" && hExpChi2NdfPerRad) {
        fout.cd();
        hExpChi2NdfPerRad->Write("exp_chi2ndf_per_radbin", TObject::kOverwrite);
        auto cChi2 = std::make_unique<TCanvas>("c_exp_chi2ndf_per_radbin", "c_exp_chi2ndf_per_radbin", 960, 720);
        cChi2->SetLeftMargin(0.14);
        cChi2->SetBottomMargin(0.12);
        cChi2->SetTicks(1, 1);
        cChi2->SetGridy(true);
        hExpChi2NdfPerRad->SetLineColor(kBlack);
        hExpChi2NdfPerRad->SetLineWidth(2);
        hExpChi2NdfPerRad->SetMinimum(0.0);
        const double ymax = hExpChi2NdfPerRad->GetMaximum();
        hExpChi2NdfPerRad->SetMaximum(ymax > 0.0 ? ymax * 1.25 : 1.0);
        hExpChi2NdfPerRad->Draw("Hist");
        cChi2->Write("c_exp_chi2ndf_per_radbin", TObject::kOverwrite);
    }

}

} // namespace
} // namespace UnifiedAnalysis
