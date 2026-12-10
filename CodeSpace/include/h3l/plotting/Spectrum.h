#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/plotting/Labels.h"

namespace UnifiedAnalysis {

inline std::unique_ptr<TCanvas> MakeFinalSpectrumCanvas(const std::string &name,
                                                        TH1D *hStat,
                                                        TGraphAsymmErrors *gSys,
                                                        TF1 *fStdFit = nullptr,
                                                        const std::string &xTitle = "",
                                                        const std::string &extraText = "",
                                                        const PlotLabelConfig &labelCfg = PlotLabelConfig{},
                                                        const std::string &isMatter = "",
                                                        double nEvents = 0.0) {
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 960, 720);
    if (!hStat) return c;

    c->cd();
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.12);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.08);
    c->SetTicks(1, 1);
    c->SetGridy(false);
    c->SetLogy();

    const bool isPtSpectrum = (extraText.rfind("cen_", 0) == 0);

    hStat->SetStats(false);
    hStat->SetMarkerStyle(20);
    hStat->SetMarkerSize(1.0);
    hStat->SetMarkerColor(kBlack);
    hStat->SetLineColor(kBlack);
    hStat->SetLineWidth(2);
    hStat->SetMinimum(std::max(1e-12, hStat->GetMinimum(1) * 0.5));
    hStat->SetTitle("");
    hStat->GetXaxis()->SetTitle(xTitle.empty() ? "x" : xTitle.c_str());
    hStat->GetYaxis()->SetTitle(isPtSpectrum ? "#frac{1}{N_{ev}} #frac{d^{2}N}{d#it{p}_{T}d#it{y}} ((GeV/#it{c})^{-1})"
                                             : "Corrected counts");
    hStat->GetXaxis()->SetTitleSize(0.05);
    hStat->GetYaxis()->SetTitleSize(0.05);
    hStat->GetYaxis()->SetTitleOffset(1.35);
    if (isPtSpectrum) {
        hStat->GetXaxis()->SetRangeUser(0.0, hStat->GetXaxis()->GetXmax());
    }
    hStat->Draw("E1 X0");

    if (gSys) {
        const int n = gSys->GetN();
        for (int i = 0; i < n; ++i) {
            double x = 0.0;
            double y = 0.0;
            gSys->GetPoint(i, x, y);
            const double exl = gSys->GetErrorXlow(i);
            const double exh = gSys->GetErrorXhigh(i);
            const double eyl = gSys->GetErrorYlow(i);
            const double eyh = gSys->GetErrorYhigh(i);
            if (!std::isfinite(x) || !std::isfinite(y)) continue;
            const double yMin = std::max(1e-20, y - eyl);
            const double yMax = std::max(yMin, y + eyh);
            TBox box(x - exl, yMin, x + exh, yMax);
            box.SetFillStyle(0);
            box.SetLineColor(kBlue + 2);
            box.SetLineWidth(2);
            box.SetLineStyle(kDashed);
            box.DrawClone("l");
        }
    }

    if (fStdFit) {
        fStdFit->SetLineColor(kRed + 1);
        fStdFit->SetLineWidth(3);
        fStdFit->Draw("SAME");
    }

    // Draw all text info in one object.
    TPaveText textBox(0.16, 0.18, 0.52, 0.38, "NDC");
    textBox.SetBorderSize(0);
    textBox.SetFillStyle(0);
    textBox.SetTextAlign(12);
    textBox.SetTextFont(42);
    textBox.SetTextSize(0.035);
    const auto expLines = BuildExperimentLines(labelCfg);
    for (const auto &line : expLines) {
        textBox.AddText(line.c_str());
    }
    const std::string decay = BuildDecayString(isMatter);
    if (!decay.empty()) {
        textBox.AddText(decay.c_str());
    }
    const std::string cenText = BuildCentralityText(extraText);
    if (!cenText.empty()) {
        textBox.AddText(cenText.c_str());
    }
    textBox.AddText(BuildEventLine(nEvents).c_str());
    textBox.DrawClone();

    // Draw Legend above text block
    TLegend *leg = new TLegend(0.16, 0.40, 0.50, 0.58);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.035);
    leg->AddEntry(hStat, "Data points", "p");
    if (gSys) {
        TLine *sysLine = new TLine();
        sysLine->SetLineColor(kBlue + 2);
        sysLine->SetLineStyle(kDashed);
        sysLine->SetLineWidth(2);
        leg->AddEntry(sysLine, "Sys. box", "l");
    }
    if (fStdFit) {
        leg->AddEntry(fStdFit, isPtSpectrum ? "Blast-Wave fit" : "Std fit", "l");
    }
    leg->Draw();

    return c;
}

} // namespace UnifiedAnalysis
