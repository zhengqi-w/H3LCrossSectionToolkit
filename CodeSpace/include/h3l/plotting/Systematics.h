#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/plotting/Labels.h"

#include <iostream>

namespace UnifiedAnalysis {

inline std::unique_ptr<TCanvas> MakeSystematicsCorrDistCanvas(const std::string &name,
                                                              TH1D *hCorrDist,
                                                              double stdCorr,
                                                              double stdCorrErr,
                                                              double cenMin,
                                                              double cenMax,
                                                              const std::string &binLabel,
                                                              double gaussFitMaxChi2Ndf,
                                                              double *usedUncertainty = nullptr) {
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 900, 700);
    if (!hCorrDist) return c;

    c->cd();
    hCorrDist->SetStats(false);
    hCorrDist->SetTitle(binLabel.c_str());
    hCorrDist->SetLineColor(kBlack);
    hCorrDist->SetLineWidth(2);
    hCorrDist->Draw("HIST");

    TLine *lineCorr = nullptr;
    TBox *bandCorr = nullptr;
    TBox *bandGauss = nullptr;
    std::unique_ptr<TF1> fgaus;
    double gausMean = std::numeric_limits<double>::quiet_NaN();
    double gausSigma = std::numeric_limits<double>::quiet_NaN();
    double gausChi2Ndf = std::numeric_limits<double>::infinity();
    bool gausAccepted = false;
    GaussianUncertaintyDecision gaussianDecision;
    gaussianDecision.reason = "insufficient_entries";
    gaussianDecision.histogramMean = hCorrDist->GetMean();
    gaussianDecision.histogramRms = hCorrDist->GetRMS();
    gaussianDecision.uncertainty = gaussianDecision.histogramRms;

    if (std::isfinite(stdCorr)) {
        const double ymax = std::max(1.0, hCorrDist->GetMaximum()) * 1.02;
        lineCorr = new TLine(stdCorr, 0.0, stdCorr, ymax);
        lineCorr->SetLineColor(kRed + 2);
        lineCorr->SetLineWidth(2);

        if (std::isfinite(stdCorrErr) && stdCorrErr > 0.0) {
            bandCorr = new TBox(stdCorr - stdCorrErr, 0.0, stdCorr + stdCorrErr, ymax);
            bandCorr->SetFillStyle(3004);
            bandCorr->SetFillColor(kOrange - 2);
            bandCorr->SetLineColor(kRed + 2);
        }
    }

    if (hCorrDist->GetEntries() > 2) {
        const double initMean = hCorrDist->GetMean();
        const double initSigma = std::max(hCorrDist->GetRMS(), 1e-9);
        fgaus = std::make_unique<TF1>((name + "_gaus").c_str(),
                                      "gaus",
                                      hCorrDist->GetXaxis()->GetXmin(),
                                      hCorrDist->GetXaxis()->GetXmax());
        fgaus->SetParameters(hCorrDist->GetMaximum(), initMean, initSigma);
        auto fitRes = hCorrDist->Fit(fgaus.get(), "QSN0");
        gausChi2Ndf = ComputeGaussianChi2Ndf(fgaus.get());
        gausAccepted = AcceptSystematicGaussianFit(fitRes, fgaus.get(), hCorrDist,
                                                  gaussFitMaxChi2Ndf, &gaussianDecision);
        if (fitRes == 0 && fgaus) {
            fgaus->SetLineColor(kGreen + 3);
            fgaus->SetLineWidth(2);
            fgaus->SetLineStyle(gausAccepted ? kSolid : kDashed);
            gausMean = fgaus->GetParameter(1);
            gausSigma = std::abs(fgaus->GetParameter(2));
            bandGauss = new TBox(gausMean - gausSigma, 0.0, gausMean + gausSigma,
                                 std::max(1.0, hCorrDist->GetMaximum()) * 1.02);
            bandGauss->SetFillStyle(3005);
            bandGauss->SetFillColor(kGreen + 1);
            bandGauss->SetLineColor(kGreen + 3);
        }
    }

    if (usedUncertainty) *usedUncertainty = gaussianDecision.uncertainty;
    std::cout << "[Info] GaussianUncertainty: " << name << ' '
              << FormatGaussianUncertaintyDecision(gaussianDecision) << std::endl;
    auto diagnostics = MakeGaussianUncertaintyDiagnostics(name + "_gaussian_uncertainty", gaussianDecision);
    c->GetListOfPrimitives()->Add(diagnostics.release());

    if (bandCorr) bandCorr->Draw("same");
    if (bandGauss) bandGauss->Draw("same");
    if (fgaus) fgaus->DrawCopy("same");
    if (lineCorr) lineCorr->Draw("same");
    hCorrDist->Draw("HIST SAME");

    auto leg = std::make_unique<TLegend>(0.58, 0.70, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->AddEntry(hCorrDist, "Trails passing cuts", "l");
    if (lineCorr) leg->AddEntry(lineCorr, "Std value", "l");
    if (bandCorr) leg->AddEntry(bandCorr, "Std stat band", "f");
    if (bandGauss) leg->AddEntry(bandGauss, "Gauss #pm1#sigma", "f");
    if (fgaus) leg->AddEntry(fgaus.get(), gausAccepted ? "Gauss fit" : "Gauss fit rejected", "l");
    leg->DrawClone();

    auto pave = std::make_unique<TPaveText>(0.14, 0.60, 0.54, 0.90, "NDC");
    pave->SetBorderSize(0);
    pave->SetFillStyle(0);
    pave->SetTextAlign(12);
    pave->SetTextFont(42);
    pave->AddText(Form("Cen: %.0f-%.0f%%", cenMin, cenMax));
    if (std::isfinite(gausMean) && std::isfinite(gausSigma)) {
        pave->AddText(Form("Gauss #mu = %.3e", gausMean));
        pave->AddText(Form("Gauss #sigma = %.3e", gausSigma));
    } else {
        pave->AddText("Gauss fit: n/a");
    }
    if (std::isfinite(gausChi2Ndf)) {
        pave->AddText(Form("Gauss #chi^{2}/ndf = %.2f (%s)",
                           gausChi2Ndf,
                           gausAccepted ? "used" : "RMS used"));
    }
    pave->AddText(Form("RMS = %.3e", hCorrDist->GetRMS()));
    pave->AddText(Form("Central = %.3e", hCorrDist->GetMean()));
    pave->AddText(Form("Estimator: %s", gausAccepted ? "Gaussian sigma" : "RMS"));
    if (!gausAccepted) {
        std::istringstream reasons(gaussianDecision.reason);
        std::string reason;
        while (std::getline(reasons, reason, ',')) pave->AddText(("Fallback: " + reason).c_str());
    }
    pave->DrawClone();

    c->Modified();
    c->Update();
    return c;
}

inline std::unique_ptr<TCanvas> MakeSystematicsDetailCanvas(const std::string &name,
                                                             TH1D *hSel,
                                                             TH1D *hAbso,
                                                             TH1D *hBr,
                                                             TH1D *hTot,
                                                             TH1D *hRef = nullptr) {
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 960, 720);
    if (!hSel || !hAbso || !hTot) return c;

    auto makeFraction = [&](TH1D *src, const char *histName, const char *title) -> std::unique_ptr<TH1D> {
        if (!src) return nullptr;
        auto h = std::unique_ptr<TH1D>(static_cast<TH1D *>(src->Clone(histName)));
        h->SetDirectory(nullptr);
        h->SetTitle(title);
        h->SetStats(false);
        h->GetYaxis()->SetTitle("Systematic uncertainty (%)");
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            const double denom = hRef ? hRef->GetBinContent(ib) : 0.0;
            const double value = h->GetBinContent(ib);
            const double frac = (std::isfinite(denom) && std::abs(denom) > 0.0 && std::isfinite(value))
                                    ? 100.0 * value / std::abs(denom)
                                    : 0.0;
            h->SetBinContent(ib, frac);
            h->SetBinError(ib, 0.0);
        }
        return h;
    };

    auto hSelFrac = makeFraction(hSel, (name + "_selection_fraction").c_str(), hTot->GetTitle());
    auto hAbsoFrac = makeFraction(hAbso, (name + "_absorption_fraction").c_str(), hTot->GetTitle());
    auto hBrFrac = makeFraction(hBr, (name + "_br_fraction").c_str(), hTot->GetTitle());
    auto hTotFrac = makeFraction(hTot, (name + "_total_fraction").c_str(), hTot->GetTitle());
    if (!hSelFrac || !hAbsoFrac || !hTotFrac) return c;

    hTotFrac->SetLineColor(kBlack);
    hTotFrac->SetLineWidth(3);
    hSelFrac->SetLineColor(kRed + 1);
    hSelFrac->SetLineWidth(2);
    hAbsoFrac->SetLineColor(kAzure + 2);
    hAbsoFrac->SetLineWidth(2);
    if (hBrFrac) {
        hBrFrac->SetLineColor(kGreen + 2);
        hBrFrac->SetLineWidth(2);
    }

    double yMax = hTotFrac->GetMaximum();
    yMax = std::max(yMax, hSelFrac->GetMaximum());
    yMax = std::max(yMax, hAbsoFrac->GetMaximum());
    if (hBrFrac) yMax = std::max(yMax, hBrFrac->GetMaximum());
    if (!(yMax > 0.0)) yMax = 1.0;
    hTotFrac->GetYaxis()->SetRangeUser(0.0, yMax * 1.25);

    c->SetLeftMargin(0.12);
    c->SetBottomMargin(0.12);
    c->SetTicks(1, 1);
    c->SetGrid(false, false);

    hTotFrac->Draw("HIST");
    hSelFrac->Draw("HIST SAME");
    hAbsoFrac->Draw("HIST SAME");
    if (hBrFrac) hBrFrac->Draw("HIST SAME");

    auto leg = std::make_unique<TLegend>(0.58, 0.64, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.035);
    leg->AddEntry(hTotFrac.get(), "Total sys", "l");
    leg->AddEntry(hSelFrac.get(), "Selection sys", "l");
    leg->AddEntry(hAbsoFrac.get(), "Absorption sys", "l");
    if (hBrFrac) leg->AddEntry(hBrFrac.get(), "BR sys", "l");
    leg->DrawClone();

    c->Modified();
    c->Update();
    // The canvas keeps pointers to drawn histograms. Transfer ownership to ROOT
    // so the percentage clones remain alive when this helper returns.
    hTotFrac->SetBit(TObject::kCanDelete);
    hSelFrac->SetBit(TObject::kCanDelete);
    hAbsoFrac->SetBit(TObject::kCanDelete);
    if (hBrFrac) hBrFrac->SetBit(TObject::kCanDelete);
    hTotFrac.release();
    hSelFrac.release();
    hAbsoFrac.release();
    if (hBrFrac) hBrFrac.release();
    return c;
}

} // namespace UnifiedAnalysis
