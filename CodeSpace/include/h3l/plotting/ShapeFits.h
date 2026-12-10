#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/plotting/Labels.h"

namespace UnifiedAnalysis {

inline std::unique_ptr<TCanvas> MakeBlastWaveFitCanvas(const std::string &name,
                                                       TH1D *hCorr,
                                                       TF1 *fBw,
                                                       double cenMin,
                                                       double cenMax,
                                                       const std::vector<std::string> &parameterTextLines = {}) {
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 960, 720);
    if (!hCorr || !fBw) return c;

    auto hDraw = std::unique_ptr<TH1D>(static_cast<TH1D *>(hCorr->Clone((name + "_hdraw").c_str())));
    if (!hDraw) return c;
    hDraw->SetDirectory(nullptr);
    const std::string plotTitle = Form("Blast-Wave Fit for %.0f-%.0f%%", cenMin, cenMax);
    c->SetTitle(plotTitle.c_str());

    c->cd();
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.12);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.10);
    c->SetTicks(1, 1);
    c->SetLogy();

    hDraw->SetStats(false);
    hDraw->SetMarkerStyle(20);
    hDraw->SetMarkerSize(1.15);
    hDraw->SetLineWidth(2);
    hDraw->SetLineColor(kBlack);
    hDraw->SetMarkerColor(kBlack);

    const double xMin = 0.0;
    const double xMax = 10.0;
    double yMin = std::numeric_limits<double>::infinity();
    double yMax = 0.0;
    for (int ib = 1; ib <= hDraw->GetNbinsX(); ++ib) {
        const double x = hDraw->GetXaxis()->GetBinCenter(ib);
        if (x < xMin || x > xMax) continue;
        const double y = hDraw->GetBinContent(ib);
        const double e = hDraw->GetBinError(ib);
        if (std::isfinite(y) && y > 0.0) {
            yMin = std::min(yMin, std::max(1e-20, y - e));
            yMax = std::max(yMax, y + e);
        }
    }
    for (double x = xMin; x <= xMax; x += 0.05) {
        const double y = fBw->Eval(x);
        if (std::isfinite(y) && y > 0.0) {
            yMin = std::min(yMin, y);
            yMax = std::max(yMax, y);
        }
    }
    if (!std::isfinite(yMin) || yMin <= 0.0) yMin = std::max(1e-14, hDraw->GetMinimum(1));
    if (!std::isfinite(yMax) || yMax <= yMin) yMax = std::max(yMin * 10.0, hDraw->GetMaximum());
    yMin *= 0.55;
    yMax *= 1.8;
    if (yMax / yMin > 1e6) yMin = yMax / 1e6;

    hDraw->SetMinimum(yMin);
    hDraw->SetMaximum(yMax);
    hDraw->SetTitle("");
    hDraw->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    hDraw->GetYaxis()->SetTitle("Corrected counts");
    hDraw->GetXaxis()->SetRangeUser(xMin, xMax);
    hDraw->GetXaxis()->SetTitleSize(0.05);
    hDraw->GetXaxis()->SetTitleOffset(1.25);
    hDraw->GetYaxis()->SetTitleSize(0.05);
    hDraw->GetYaxis()->SetTitleOffset(1.35);
    auto *hDrawObj = dynamic_cast<TH1D *>(hDraw->DrawCopy("E1"));

    fBw->SetLineColor(kRed + 1);
    fBw->SetLineWidth(3);
    fBw->SetLineStyle(kSolid);
    fBw->SetRange(xMin, xMax);
    fBw->Draw("SAME");

    auto leg = std::make_unique<TLegend>(0.62, 0.76, 0.90, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.036);
    leg->AddEntry(hDrawObj ? hDrawObj : hCorr, "Corrected spectrum", "lep");
    leg->AddEntry(fBw, "BGBW fit", "l");
    leg->DrawClone();

    TLatex title;
    title.SetNDC();
    title.SetTextFont(42);
    title.SetTextSize(0.040);
    title.SetTextAlign(13);
    title.DrawLatex(0.16, 0.91, plotTitle.c_str());

    auto pave = std::make_unique<TPaveText>(0.16, 0.15, 0.58, 0.49, "NDC");
    pave->SetBorderSize(0);
    pave->SetFillStyle(0);
    pave->SetTextAlign(12);
    pave->SetTextFont(42);
    pave->SetTextSize(0.030);
    const double chi2 = fBw->GetChisquare();
    const int ndf = fBw->GetNDF();
    const double fitProb = (ndf > 0) ? TMath::Prob(chi2, ndf) : 0.0;
    pave->AddText(Form("Cen: %.0f-%.0f%%", cenMin, cenMax));
    if (!parameterTextLines.empty()) {
        for (const auto &line : parameterTextLines) pave->AddText(line.c_str());
    } else {
        pave->AddText(Form("#beta = %.3f #pm %.3f", fBw->GetParameter(1), fBw->GetParError(1)));
        pave->AddText(Form("T = %.3f #pm %.3f", fBw->GetParameter(2), fBw->GetParError(2)));
        pave->AddText(Form("n = %.3f #pm %.3f", fBw->GetParameter(3), fBw->GetParError(3)));
        pave->AddText(Form("Norm = %.3g #pm %.3g", fBw->GetParameter(4), fBw->GetParError(4)));
    }
    pave->AddText(Form("#chi^{2}/ndf = %.2f / %d", chi2, ndf));
    pave->AddText(Form("Fit prob. = %.3f", fitProb));
    pave->DrawClone();

    c->Modified();
    c->Update();
    return c;
}

inline std::unique_ptr<TCanvas> MakeExponentialFitCanvas(const std::string &name,
                                                         TH1D *hCorr,
                                                         TF1 *fExpo,
                                                         const std::string &xTitle,
                                                         double tauPs,
                                                         double tauPsErr) {
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 960, 720);
    if (!hCorr || !fExpo) return c;

    c->cd();
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.12);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetTicks(1, 1);
    c->SetGridy(true);
    c->SetLogy();

    hCorr->SetStats(false);
    hCorr->SetMinimum(std::max(1e-3, hCorr->GetMinimum(1) * 0.5));
    hCorr->SetLineColor(kAzure + 2);
    hCorr->SetMarkerColor(kAzure + 2);
    hCorr->SetMarkerStyle(20);
    hCorr->SetMarkerSize(1.1);
    hCorr->GetXaxis()->SetTitle(xTitle.c_str());
    hCorr->GetXaxis()->SetTitleSize(0.05);
    hCorr->GetXaxis()->SetLabelSize(0.045);
    hCorr->GetYaxis()->SetTitle("Corrected counts");
    hCorr->GetYaxis()->SetTitleSize(0.05);
    hCorr->GetYaxis()->SetTitleOffset(1.25);
    hCorr->GetYaxis()->SetLabelSize(0.045);
    hCorr->Draw("E1");

    fExpo->SetLineColor(kRed + 1);
    fExpo->SetLineWidth(3);
    fExpo->Draw("SAME");

    auto leg = std::make_unique<TLegend>(0.60, 0.70, 0.90, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.042);
    leg->AddEntry(hCorr, "Corrected spectrum", "lep");
    leg->AddEntry(fExpo, "Exp fit", "l");
    leg->DrawClone();

    const double chi2 = fExpo->GetChisquare();
    const int ndf = fExpo->GetNDF();
    const double fitProb = (ndf > 0) ? TMath::Prob(chi2, ndf) : 0.0;

    auto pave = std::make_unique<TPaveText>(0.18, 0.70, 0.56, 0.90, "NDC");
    pave->SetFillStyle(0);
    pave->SetBorderSize(0);
    pave->SetTextAlign(12);
    pave->SetTextSize(0.042);
    pave->AddText(Form("#tau = %.2f #pm %.2f ps", tauPs, tauPsErr));
    pave->AddText(Form("#chi^{2}/ndf = %.2f / %d", chi2, ndf));
    pave->AddText(Form("Fit prob. = %.3f", fitProb));
    pave->DrawClone();

    c->Modified();
    c->Update();
    return c;
}

} // namespace UnifiedAnalysis
