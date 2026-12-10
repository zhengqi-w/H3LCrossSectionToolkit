#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

void IntegratedYieldStudy::Summary() {
    out.systBranchingRatio = cfg.doSystematics
                                  ? std::abs(yNom) * std::max(0.0, cfg.branchingRatioFractionalUncertainty)
                                  : 0.0;
    out.systTotal = std::sqrt(out.systExtrapolation * out.systExtrapolation +
                              out.systFitFunction * out.systFitFunction +
                              out.systAbsorption * out.systAbsorption +
                              out.systTrails * out.systTrails +
                              out.systBranchingRatio * out.systBranchingRatio);

    out.hSystSources = std::make_unique<TH1D>(("h_integral_syst_sources_" + input.groupTag).c_str(),
                                              ";Source;Absolute uncertainty",
                                              5,
                                              0.5,
                                              5.5);
    out.hSystSources->SetDirectory(nullptr);
    out.hSystSources->SetStats(false);
    out.hSystSources->GetXaxis()->SetBinLabel(1, "Extrap");
    out.hSystSources->GetXaxis()->SetBinLabel(2, "FitFunc");
    out.hSystSources->GetXaxis()->SetBinLabel(3, "Absorption");
    out.hSystSources->GetXaxis()->SetBinLabel(4, "CorrTrails");
    out.hSystSources->GetXaxis()->SetBinLabel(5, "Branching");
    out.hSystSources->SetBinContent(1, out.systExtrapolation);
    out.hSystSources->SetBinContent(2, out.systFitFunction);
    out.hSystSources->SetBinContent(3, out.systAbsorption);
    out.hSystSources->SetBinContent(4, out.systTrails);
    out.hSystSources->SetBinContent(5, out.systBranchingRatio);

    out.hSystSourceFractions = std::make_unique<TH1D>(("h_integral_syst_source_fractions_" + input.groupTag).c_str(),
                                                      ";Source;Uncertainty / integrated yield (%)",
                                                      5,
                                                      0.5,
                                                      5.5);
    out.hSystSourceFractions->SetDirectory(nullptr);
    out.hSystSourceFractions->SetStats(false);
    out.hSystSourceFractions->GetXaxis()->SetBinLabel(1, "Extrap");
    out.hSystSourceFractions->GetXaxis()->SetBinLabel(2, "FitFunc");
    out.hSystSourceFractions->GetXaxis()->SetBinLabel(3, "Absorption");
    out.hSystSourceFractions->GetXaxis()->SetBinLabel(4, "CorrTrails");
    out.hSystSourceFractions->GetXaxis()->SetBinLabel(5, "Branching");
    const double fracDen = std::abs(out.value);
    if (fracDen > 0.0) {
        out.hSystSourceFractions->SetBinContent(1, 100.0 * out.systExtrapolation / fracDen);
        out.hSystSourceFractions->SetBinContent(2, 100.0 * out.systFitFunction / fracDen);
        out.hSystSourceFractions->SetBinContent(3, 100.0 * out.systAbsorption / fracDen);
        out.hSystSourceFractions->SetBinContent(4, 100.0 * out.systTrails / fracDen);
        out.hSystSourceFractions->SetBinContent(5, 100.0 * out.systBranchingRatio / fracDen);
    }

    out.cSources = std::make_unique<TCanvas>(("c_integral_syst_sources_" + input.groupTag).c_str(), "", 900, 700);
    out.cSources->cd();
    out.cSources->SetLeftMargin(0.12);
    out.cSources->SetBottomMargin(0.14);
    out.hSystSourceFractions->SetFillColor(kOrange - 3);
    out.hSystSourceFractions->SetLineColor(kBlack);
    out.hSystSourceFractions->Draw("HIST");

    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.035);
    latex.DrawLatex(0.15, 0.88, Form("Integrated yield %.0f-%.0f%% = %.4e #pm %.4e (stat) #pm %.4e (sys)",
                                     input.cenMin,
                                     input.cenMax,
                                     out.value,
                                     out.statErr,
                                     out.systTotal));

    out.hIntegralYieldOneBin = std::make_unique<TH1D>(("h_integral_yield_onebin_" + input.groupTag).c_str(),
                                                      ";Centrality;Integrated yield",
                                                      1,
                                                      0.0,
                                                      1.0);
    out.hIntegralYieldOneBin->SetDirectory(nullptr);
    out.hIntegralYieldOneBin->SetStats(false);
    out.hIntegralYieldOneBin->GetXaxis()->SetBinLabel(1, Form("%.0f-%.0f%%", input.cenMin, input.cenMax));
    out.hIntegralYieldOneBin->SetBinContent(1, out.value);
    out.hIntegralYieldOneBin->SetBinError(1, out.statErr);
    out.hIntegralYieldOneBin->SetMarkerStyle(20);
    out.hIntegralYieldOneBin->SetMarkerColor(kBlack);
    out.hIntegralYieldOneBin->SetLineColor(kBlack);

    out.cIntegralYieldOneBin = std::make_unique<TCanvas>(("c_integral_yield_onebin_" + input.groupTag).c_str(), "", 900, 700);
    out.cIntegralYieldOneBin->cd();
    out.cIntegralYieldOneBin->SetLeftMargin(0.14);
    out.cIntegralYieldOneBin->SetBottomMargin(0.12);
    const double yLow = std::max(0.0, out.value - 1.8 * (out.statErr + out.systTotal));
    const double yHigh = out.value + 1.8 * (out.statErr + out.systTotal);
    out.hIntegralYieldOneBin->GetYaxis()->SetRangeUser(yLow, yHigh > yLow ? yHigh : out.value * 1.2 + 1e-12);
    out.hIntegralYieldOneBin->Draw("E1");
    TBox sysBox(0.25, out.value - out.systTotal, 0.75, out.value + out.systTotal);
    sysBox.SetFillColorAlpha(kAzure + 1, 0.25);
    sysBox.SetLineColor(kAzure + 2);
    sysBox.DrawClone("same");
    out.hIntegralYieldOneBin->Draw("E1 SAME");
    TLegend yieldLeg(0.54, 0.75, 0.90, 0.90);
    yieldLeg.SetBorderSize(0);
    yieldLeg.SetFillStyle(0);
    yieldLeg.SetTextSize(0.035);
    yieldLeg.AddEntry(out.hIntegralYieldOneBin.get(), "Statistical uncertainty", "lep");
    yieldLeg.AddEntry(&sysBox, "Total systematic uncertainty", "f");
    yieldLeg.DrawClone();
    TPaveText yieldText(0.15, 0.62, 0.56, 0.90, "NDC");
    yieldText.SetBorderSize(0);
    yieldText.SetFillStyle(0);
    yieldText.SetTextAlign(12);
    yieldText.SetTextFont(42);
    yieldText.SetTextSize(0.035);
    if (!cfg.performanceLabel.empty() || cfg.usePerformanceLabel) {
        yieldText.AddText((cfg.usePerformanceLabel ? cfg.performanceLabel : "ALICE").c_str());
    }
    if (!cfg.collisionSystem.empty() || !cfg.collisionEnergy.empty()) {
        yieldText.AddText((cfg.collisionSystem + " " + cfg.collisionEnergy).c_str());
    }
    if (!cfg.period.empty() || !cfg.periodMark.empty()) {
        yieldText.AddText((cfg.period + " " + cfg.periodMark).c_str());
    }
    const std::string decay = BuildIntegralDecayString(cfg.isMatter);
    if (!decay.empty()) {
        yieldText.AddText(decay.c_str());
    }
    yieldText.AddText(Form("Centrality %.0f-%.0f%%", input.cenMin, input.cenMax));
    yieldText.AddText(Form("Y = %.4e", out.value));
    yieldText.AddText(Form("stat = %.4e, syst = %.4e", out.statErr, out.systTotal));
    yieldText.DrawClone();

    std::cout << "[Info] IntegralYield: done group " << input.groupTag
              << ", nominalUsed=" << usedNominalName
              << ", value=" << out.value
              << ", stat=" << out.statErr
              << ", sys=" << out.systTotal
              << std::endl;

    out.ok = true;
}

} // namespace UnifiedAnalysis::integral_detail
