#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

void IntegratedYieldStudy::FunctionChoice() {
    // Fit-function systematic and fit comparison canvas.
    std::vector<double> fitFuncIntegrals{yNom};
    int nAcceptedNonNominalFitFuncs = 0;
    std::vector<std::string> fitNames = cfg.doSystematics ? activeFitFuncCandidates
                                                          : std::vector<std::string>{usedNominalName};
    if (fitNames.empty()) fitNames.push_back(usedNominalName);

    out.cNominalAndFunctions = std::make_unique<TCanvas>(("c_integral_funcs_" + input.groupTag).c_str(), "", 900, 700);
    out.cNominalAndFunctions->cd();
    out.cNominalAndFunctions->SetLogy(false);
    out.cNominalAndFunctions->SetLeftMargin(0.14);
    out.cNominalAndFunctions->SetBottomMargin(0.12);
    out.cNominalAndFunctions->SetRightMargin(0.04);
    out.cNominalAndFunctions->SetTopMargin(0.06);
    out.cNominalAndFunctions->SetTicks(1, 1);
    h->SetStats(false);
    h->SetMarkerStyle(20);
    h->SetMarkerSize(1.0);
    h->SetMarkerColor(kBlack);
    h->SetLineColor(kBlack);
    h->SetLineWidth(2);
    h->SetTitle("");
    const double xPlotMin = 0.0;
    const double xPlotMax = 10.0;
    double yPlotMin = std::numeric_limits<double>::infinity();
    double yPlotMax = 0.0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double x = h->GetXaxis()->GetBinCenter(ib);
        if (x < xPlotMin || x > xPlotMax) continue;
        const double y = h->GetBinContent(ib);
        const double eStat = h->GetBinError(ib);
        const double eSys = input.hCorrectedSyst ? input.hCorrectedSyst->GetBinContent(ib) : 0.0;
        if (std::isfinite(y) && y > 0.0) {
            yPlotMin = std::min(yPlotMin, std::max(1e-20, y - eStat - eSys));
            yPlotMax = std::max(yPlotMax, y + eStat + eSys);
        }
    }
    if (!std::isfinite(yPlotMin) || yPlotMin <= 0.0) yPlotMin = std::max(1e-12, h->GetMinimum(1));
    if (!std::isfinite(yPlotMax) || yPlotMax <= yPlotMin) yPlotMax = std::max(yPlotMin * 10.0, h->GetMaximum());
    yPlotMin *= 0.55;
    yPlotMax *= 1.55;
    if (yPlotMax / yPlotMin > 1e5) yPlotMin = yPlotMax / 1e5;
    auto *fitFrame = out.cNominalAndFunctions->DrawFrame(xPlotMin,
                                                         yPlotMin,
                                                         xPlotMax,
                                                         yPlotMax);
    fitFrame->SetTitle("");
    fitFrame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    fitFrame->GetYaxis()->SetTitle("#frac{1}{N_{ev}} #frac{d^{2}N}{d#it{p}_{T}d#it{y}} ((GeV/#it{c})^{-1})");
    fitFrame->GetYaxis()->SetTitleOffset(1.35);

    if (input.hCorrectedSyst) {
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            const double x = h->GetXaxis()->GetBinCenter(ib);
            const double y = h->GetBinContent(ib);
            const double ey = input.hCorrectedSyst->GetBinContent(ib);
            if (!std::isfinite(y) || !std::isfinite(ey) || ey <= 0.0) continue;
            const double halfWidth = 0.5 * h->GetXaxis()->GetBinWidth(ib);
            TBox box(x - halfWidth, std::max(1e-20, y - ey), x + halfWidth, y + ey);
            box.SetFillStyle(0);
            box.SetLineColor(kBlue + 2);
            box.SetLineWidth(2);
            box.SetLineStyle(kDashed);
            box.DrawClone("l");
        }
    }
    h->Draw("E1 X0 SAME");

    TLegend leg(0.52, 0.62, 0.90, 0.90);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.032);
    leg.AddEntry(h, "Corrected spectrum (stat.)", "lep");
    if (input.hCorrectedSyst) {
        auto *sysLine = new TLine();
        sysLine->SetLineColor(kBlue + 2);
        sysLine->SetLineStyle(kDashed);
        sysLine->SetLineWidth(2);
        leg.AddEntry(sysLine, "Point-to-point syst.", "l");
    }

    const std::map<std::string, int> funcColors = {
        {"fBGBW", kRed + 1},
        {"fBGBWRun2PiKp", kOrange + 7},
        {"fBGBWRun2He3", kMagenta + 2},
        {"fLevi", kAzure + 2},
        {"fBoltzmann", kGreen + 2},
        {"fPtExp", kMagenta + 2},
        {"fTsallisBW", kViolet + 1},
        {"fLogPolyPt", kOrange + 7},
        {"fLogPolyMt", kRed + 3}};
    const double nominalFitFuncChi2Ndf = ComputeSpectrumChi2Ndf(h, out.fNominal.get(), fitMin, fitMax);
    const double fitFuncMaxChi2Ndf =
        (std::isfinite(cfg.fitFuncMaxChi2Ndf) && cfg.fitFuncMaxChi2Ndf > 0.0)
            ? cfg.fitFuncMaxChi2Ndf
            : std::max(5.0, 2.0 * nominalFitFuncChi2Ndf + 1.0);
    std::vector<std::string> chi2Lines;
    std::vector<std::string> curveLabels;
    std::vector<std::vector<std::string>> parameterTextBlocks;
    for (const auto &name : fitNames) {
        TFitResultPtr fitRes;
        auto f = FitSpectrumFunctionBestSeed(h,
                                             name,
                                             input.groupTag + "_" + name,
                                             activeFitFuncParameters,
                                             fitMin,
                                             fitMax,
                                             &fitRes,
                                             false,
                                             name == usedNominalName ? nullptr : &cfg);
        if (!f) {
            std::cout << "[Warn] IntegralYield: skip fit-func source, fit failed for "
                      << name << " in group " << input.groupTag << std::endl;
            continue;
        }
        const double chi2Ndf = ComputeChi2Ndf(f.get());
        double lowPtMax = std::numeric_limits<double>::quiet_NaN();
        double lowPtRef = std::numeric_limits<double>::quiet_NaN();
        const bool rejectedByLowPt = name != usedNominalName &&
                                     !PassLowPtExtrapolationGuard(h, f.get(), cfg, &lowPtMax, &lowPtRef);
        const bool rejectedByChi2 = cfg.rejectFitFuncByChi2 &&
                                    name != usedNominalName &&
                                    std::isfinite(chi2Ndf) &&
                                    chi2Ndf > fitFuncMaxChi2Ndf;
        chi2Lines.push_back(Form("%s: #chi^{2}/ndf = %.2f%s%s",
                                 name.c_str(),
                                 chi2Ndf,
                                 rejectedByChi2 ? " rejected" : "",
                                 rejectedByLowPt ? " low-p_{T}" : ""));
        if (rejectedByChi2) {
            std::cout << "[Warn] IntegralYield: reject fit function " << name
                      << " in " << input.groupTag << " by chi2/ndf=" << chi2Ndf
                      << " > " << fitFuncMaxChi2Ndf << std::endl;
        }
        if (rejectedByLowPt) {
            std::cout << "[Warn] IntegralYield: reject fit function " << name
                      << " in " << input.groupTag
                      << " by low-pT guard, maxLowPt=" << lowPtMax
                      << " > " << cfg.lowPtMaxFactor << " * firstMeasuredRef=" << lowPtRef
                      << std::endl;
        }
        const auto itColor = funcColors.find(name);
        const int lineColor = itColor != funcColors.end() ? itColor->second : kGray + 2;
        auto gCurve = std::make_unique<TGraph>();
        gCurve->SetName((input.groupTag + "_" + name + "_curve").c_str());
        gCurve->SetLineColor(lineColor);
        gCurve->SetLineWidth(name == usedNominalName ? 3 : 2);
        gCurve->SetLineStyle(name == usedNominalName ? kSolid : kDashed);
        const int nCurvePoints = 400;
        const double xCurveMin = xPlotMin;
        const double xCurveMax = xPlotMax;
        for (int ipt = 0; ipt < nCurvePoints; ++ipt) {
            const double x = xCurveMin + (xCurveMax - xCurveMin) * static_cast<double>(ipt) /
                                           static_cast<double>(nCurvePoints - 1);
            const double y = f->Eval(x);
            if (std::isfinite(y) && y > 0.0) gCurve->SetPoint(gCurve->GetN(), x, y);
        }
        gCurve->DrawClone("L SAME");
        curveGraphs.push_back(std::move(gCurve));
        std::string legLabel = (name == usedNominalName) ? (name + " (std.)") : name;
        if (rejectedByChi2 || rejectedByLowPt) legLabel += " (rejected)";
        leg.AddEntry(curveGraphs.back().get(), legLabel.c_str(), "l");
        curveLabels.push_back(legLabel);
        parameterTextBlocks.push_back(BuildSpectrumParameterTextLines(name, f.get(), activeFitFuncParameters));
        if (name != usedNominalName) {
            auto rows = BuildIntegralFitParameterRows(name,
                                                      f.get(),
                                                      activeFitFuncParameters,
                                                      &fitRes,
                                                      false,
                                                      rejectedByChi2,
                                                      rejectedByLowPt);
            out.fitParameterRows.insert(out.fitParameterRows.end(),
                                        std::make_move_iterator(rows.begin()),
                                        std::make_move_iterator(rows.end()));
        }
        const double yi = ComputeHybridIntegral(h, f.get(), cfg, measuredEdges);
        if (name != usedNominalName && !rejectedByChi2 && !rejectedByLowPt) {
            fitFuncIntegrals.push_back(yi);
            ++nAcceptedNonNominalFitFuncs;
        }
        out.fFitCandidates.push_back(std::move(f));
    }
    leg.DrawClone();
    auto fitText = MakeIntegralLabelBox(input, cfg, 0.16, 0.68, 0.50, 0.90);
    fitText->DrawClone();
    const auto [fitFuncMeanYield, fitFuncRmsYield] = ComputeMeanRms(fitFuncIntegrals);
    out.systFitFunction = fitFuncRmsYield;
    if (cfg.doSystematics && nAcceptedNonNominalFitFuncs <= 0 && fitNames.size() > 1) {
        out.systFitFunction = std::abs(yNom) * std::max(0.0, cfg.fitFuncFallbackFraction);
        chi2Lines.push_back(Form("Fit-func fallback syst = %.1f%%", 100.0 * cfg.fitFuncFallbackFraction));
        std::cout << "[Warn] IntegralYield: no accepted non-nominal fit functions in "
                  << input.groupTag << ", use fallback fit-function systematic "
                  << 100.0 * cfg.fitFuncFallbackFraction << "%" << std::endl;
    } else if (cfg.doSystematics) {
        chi2Lines.push_back(Form("Fit-func syst: RMS(all yields)=%.3e", out.systFitFunction));
        std::cout << "[Info] IntegralYield: fit-function systematic for " << input.groupTag
                  << " uses RMS of " << fitFuncIntegrals.size()
                  << " integrated yields, mean=" << fitFuncMeanYield
                  << ", rms=" << out.systFitFunction << std::endl;
    }
    auto chi2Text = std::make_unique<TPaveText>(0.16, 0.46, 0.50, 0.66, "NDC");
    chi2Text->SetBorderSize(0);
    chi2Text->SetFillStyle(0);
    chi2Text->SetTextAlign(12);
    chi2Text->SetTextFont(42);
    chi2Text->SetTextSize(0.030);
    const std::string chi2CutLine = cfg.rejectFitFuncByChi2
                                        ? (cfg.fitFuncMaxChi2Ndf > 0.0
                                               ? Form("Fit #chi^{2}/ndf cut: < %.1f", fitFuncMaxChi2Ndf)
                                               : Form("Fit #chi^{2}/ndf dyn cut: < %.1f", fitFuncMaxChi2Ndf))
                                        : "Fit #chi^{2}/ndf cut: off";
    chi2Text->AddText(chi2CutLine.c_str());
    for (const auto &line : chi2Lines) chi2Text->AddText(line.c_str());
    chi2Text->DrawClone();

    out.cFitFunctionParameters = std::make_unique<TCanvas>(("c_integral_func_params_" + input.groupTag).c_str(), "", 900, 700);
    out.cFitFunctionParameters->cd();
    out.cFitFunctionParameters->SetLogy(false);
    out.cFitFunctionParameters->SetLeftMargin(0.14);
    out.cFitFunctionParameters->SetBottomMargin(0.12);
    out.cFitFunctionParameters->SetRightMargin(0.04);
    out.cFitFunctionParameters->SetTopMargin(0.06);
    out.cFitFunctionParameters->SetTicks(1, 1);
    auto *paramFrame = out.cFitFunctionParameters->DrawFrame(xPlotMin,
                                                             yPlotMin,
                                                             xPlotMax,
                                                             yPlotMax);
    paramFrame->SetTitle("");
    paramFrame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    paramFrame->GetYaxis()->SetTitle("#frac{1}{N_{ev}} #frac{d^{2}N}{d#it{p}_{T}d#it{y}} ((GeV/#it{c})^{-1})");
    paramFrame->GetYaxis()->SetTitleOffset(1.35);
    if (input.hCorrectedSyst) {
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            const double x = h->GetXaxis()->GetBinCenter(ib);
            const double y = h->GetBinContent(ib);
            const double ey = input.hCorrectedSyst->GetBinContent(ib);
            if (!std::isfinite(y) || !std::isfinite(ey) || ey <= 0.0) continue;
            const double halfWidth = 0.5 * h->GetXaxis()->GetBinWidth(ib);
            TBox box(x - halfWidth, std::max(1e-20, y - ey), x + halfWidth, y + ey);
            box.SetFillStyle(0);
            box.SetLineColor(kBlue + 2);
            box.SetLineWidth(2);
            box.SetLineStyle(kDashed);
            box.DrawClone("l");
        }
    }
    h->Draw("E1 X0 SAME");
    TLegend paramLeg(0.58, 0.66, 0.90, 0.90);
    paramLeg.SetBorderSize(0);
    paramLeg.SetFillStyle(0);
    paramLeg.SetTextFont(42);
    paramLeg.SetTextSize(0.032);
    for (size_t i = 0; i < curveGraphs.size(); ++i) {
        curveGraphs[i]->DrawClone("L SAME");
        const std::string label = (i < curveLabels.size()) ? curveLabels[i] : curveGraphs[i]->GetName();
        paramLeg.AddEntry(curveGraphs[i].get(), label.c_str(), "l");
    }
    paramLeg.DrawClone();
    auto paramText = std::make_unique<TPaveText>(0.16, 0.34, 0.56, 0.90, "NDC");
    paramText->SetBorderSize(0);
    paramText->SetFillStyle(0);
    paramText->SetTextAlign(12);
    paramText->SetTextFont(42);
    paramText->SetTextSize(0.022);
    for (const auto &block : parameterTextBlocks) {
        for (const auto &line : block) paramText->AddText(line.c_str());
    }
    paramText->DrawClone();
}

} // namespace UnifiedAnalysis::integral_detail
