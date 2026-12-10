#pragma once

#include "Dependencies.h"
#include "RatioAbsorption.h"
#include "h3l/fitting/GaussianUncertainty.h"

namespace UnifiedAnalysis { namespace {

double DrawGaussianToyDistribution(TH1D *hist,
                                   double nominal,
                                   double statSigma,
                                   double gaussMaxChi2Ndf,
                                   const std::string &canvasName,
                                   const std::string &xTitle,
                                   const std::string &label,
                                   TDirectory *outDir,
                                   const std::filesystem::path &pdfDir,
                                   bool signedDomain) {
    if (!hist || !outDir) return 0.0;
    auto c = std::make_unique<TCanvas>(canvasName.c_str(), canvasName.c_str(), 900, 700);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);
    hist->SetStats(false);
    hist->SetLineColor(kAzure + 2);
    hist->SetFillColorAlpha(kAzure - 9, 0.35);
    hist->SetTitle((";" + xTitle + ";Entries").c_str());

    const double statAbs = std::abs(statSigma);
    double fitLow = hist->GetXaxis()->GetXmin();
    double fitHigh = hist->GetXaxis()->GetXmax();
    if (std::isfinite(nominal) && std::isfinite(statAbs) && statAbs > 0.0) {
        fitLow = signedDomain ? nominal - 3.0 * statAbs : std::max(0.0, nominal - 3.0 * statAbs);
        fitHigh = nominal + 3.0 * statAbs;
    }

    int fitFirstBin = 1;
    int fitLastBin = hist->GetNbinsX();
    if (fitHigh > fitLow) {
        fitFirstBin = std::max(1, hist->GetXaxis()->FindFixBin(fitLow + 1e-12));
        fitLastBin = std::min(hist->GetNbinsX(), hist->GetXaxis()->FindFixBin(fitHigh - 1e-12));
    }
    hist->GetXaxis()->SetRange(fitFirstBin, fitLastBin);
    const double inWindowEntries = hist->Integral(fitFirstBin, fitLastBin);
    const double inWindowMean = hist->GetMean();
    const double inWindowRms = hist->GetRMS();
    hist->GetXaxis()->SetRange(0, 0);
    hist->Draw("HIST");

    TF1 gaus((std::string("f_") + canvasName + "_gaus").c_str(), "gaus",
             fitLow, fitHigh);
    gaus.SetLineColor(kRed + 1);
    gaus.SetLineWidth(2);
    bool useGauss = false;
    double gaussChi2Ndf = -1.0;
    GaussianUncertaintyDecision gaussDecision;
    gaussDecision.reason = "insufficient_entries";
    gaussDecision.histogramMean = inWindowMean;
    gaussDecision.histogramRms = inWindowRms;
    gaussDecision.uncertainty = inWindowRms;
    if (inWindowEntries > 10.0) {
        gaus.SetParameters(std::max(1.0, hist->GetMaximum()), nominal,
                           std::max(1e-9, std::min(inWindowRms, statAbs > 0.0 ? statAbs : inWindowRms)));
        const TFitResultPtr fitResult = hist->Fit(&gaus, "Q0RS");
        gaussChi2Ndf = gaus.GetNDF() > 0 ? gaus.GetChisquare() / static_cast<double>(gaus.GetNDF()) : -1.0;
        // Retain the ratio path's strict chi2 threshold and nonpositive-disable convention.
        const double qualityChi2Limit = gaussMaxChi2Ndf <= 0.0
                                            ? std::numeric_limits<double>::infinity()
                                            : std::nextafter(gaussMaxChi2Ndf, -std::numeric_limits<double>::infinity());
        hist->GetXaxis()->SetRange(fitFirstBin, fitLastBin);
        gaussDecision = EvaluateGaussianUncertainty(fitResult, &gaus, hist, qualityChi2Limit);
        hist->GetXaxis()->SetRange(0, 0);
        useGauss = gaussDecision.accepted;
        gaus.Draw("SAME");
    }
    const double chosenSigma = useGauss ? std::abs(gaus.GetParameter(2)) : inWindowRms;
    gaussDecision.uncertainty = chosenSigma;
    auto gaussDiagnostics = MakeGaussianUncertaintyDiagnostics(canvasName + "_gaussian_uncertainty", gaussDecision);
    c->GetListOfPrimitives()->Add(gaussDiagnostics.release());
    std::cout << "[Info] GaussianUncertainty: " << canvasName << " "
              << FormatGaussianUncertaintyDecision(gaussDecision) << std::endl;
    const double yTop = hist->GetMaximum() * 1.08;
    TBox statBand(fitLow, 0.0, fitHigh, yTop);
    statBand.SetFillColorAlpha(kGray + 1, 0.18);
    statBand.SetLineColor(kGray + 2);
    statBand.SetLineStyle(2);
    statBand.Draw("SAME");
    TBox sigmaBand(signedDomain ? nominal - chosenSigma : std::max(0.0, nominal - chosenSigma),
                   0.0, nominal + chosenSigma, yTop * 0.92);
    sigmaBand.SetFillStyle(0);
    sigmaBand.SetLineColor(useGauss ? kRed + 1 : kMagenta + 2);
    sigmaBand.SetLineStyle(useGauss ? 2 : 3);
    sigmaBand.SetLineWidth(2);
    sigmaBand.Draw("SAME");
    hist->Draw("HIST SAME");
    if (inWindowEntries > 10.0) gaus.Draw("SAME");
    TLine line(nominal, 0.0, nominal, hist->GetMaximum() * 1.08);
    line.SetLineColor(kBlack);
    line.SetLineStyle(2);
    line.SetLineWidth(2);
    line.Draw("SAME");

    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.038);
    text.DrawLatex(0.17, 0.86, label.c_str());
    text.DrawLatex(0.17, 0.81, Form("Nominal = %.4g", nominal));
    if (inWindowEntries > 10.0) {
        text.DrawLatex(0.17, 0.76, Form("#mu = %.4g, #sigma = %.4g", gaus.GetParameter(1), gaus.GetParameter(2)));
        if (gaussChi2Ndf >= 0.0) text.DrawLatex(0.17, 0.71, Form("#chi^{2}/ndf = %.2f", gaussChi2Ndf));
    }
    text.DrawLatex(0.17, 0.66, Form("Used #sigma = %.4g (%s)", chosenSigma, useGauss ? "Gauss" : "RMS"));
    text.DrawLatex(0.17, 0.61, ("Estimator: " + gaussDecision.estimator).c_str());
    if (!useGauss) {
        const auto firstReason = gaussDecision.reason.substr(0, gaussDecision.reason.find(','));
        text.DrawLatex(0.17, 0.56, ("RMS reason: " + firstReason).c_str());
    }
    TLegend leg(0.58, 0.70, 0.88, 0.86);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.AddEntry(&statBand, "Fit range: nominal #pm 3#sigma_{stat}", "f");
    leg.AddEntry(&sigmaBand, useGauss ? "Gauss #sigma" : "RMS fallback", "l");
    leg.AddEntry(&line, "Nominal", "l");
    leg.Draw("SAME");

    outDir->cd();
    hist->Write(hist->GetName(), TObject::kOverwrite);
    gaus.Write(gaus.GetName(), TObject::kOverwrite);
    c->Write(c->GetName(), TObject::kOverwrite);
    std::filesystem::create_directories(pdfDir);
    c->SaveAs((pdfDir / (canvasName + ".pdf")).string().c_str());
    return chosenSigma;
}

void UpdateRatioTotalSysFromSources(TH1D *hTotal,
                                    TH1D *hSelection,
                                    TH1D *hAbsorption) {
    if (!hTotal) return;
    auto sourceValue = [](TH1D *h, int ib) {
        if (!h) return 0.0;
        return std::max(std::abs(h->GetBinContent(ib)), std::abs(h->GetBinError(ib)));
    };
    for (int ib = 1; ib <= hTotal->GetNbinsX(); ++ib) {
        const double sel = sourceValue(hSelection, ib);
        const double abs = sourceValue(hAbsorption, ib);
        const double total = std::sqrt(std::max(0.0, sel * sel + abs * abs));
        hTotal->SetBinContent(ib, total);
        hTotal->SetBinError(ib, total);
    }
}

void DrawRatioSystematicSourceOverview(TH1D *hRatio,
                                       TH1D *hSelection,
                                       TH1D *hAbsorption,
                                       TH1D *hTotal,
                                       TF1 *pol0,
                                       double pol0SelectionSys,
                                       double pol0AbsorptionSys,
                                       double pol0TotalSys,
                                       const std::string &group,
                                       TDirectory *outDir,
                                       const std::filesystem::path &pdfDir) {
    if (!hRatio || !outDir) return;
    std::filesystem::create_directories(pdfDir);
    if (hTotal) hTotal->SetTitle((";" + std::string(hRatio->GetXaxis()->GetTitle()) + ";Systematic uncertainty (%)").c_str());
    auto cPerPt = MakeSystematicsDetailCanvas("c_matter_antimatter_ratio_sys_details_" + SanitizeName(group),
                                              hSelection,
                                              hAbsorption,
                                              nullptr,
                                              hTotal,
                                              hRatio);
    if (cPerPt) {
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.038);
        text.DrawLatex(0.16, 0.92, (group + " antimatter/matter ratio").c_str());
        outDir->cd();
        cPerPt->Write(cPerPt->GetName(), TObject::kOverwrite);
        cPerPt->SaveAs((pdfDir / (std::string(cPerPt->GetName()) + ".pdf")).string().c_str());
    }

    const double pol0Nominal = pol0 ? std::abs(pol0->GetParameter(0)) : 0.0;
    auto hPol0Frac = std::make_unique<TH1D>(("h_matter_antimatter_ratio_pol0_syst_fraction_" + SanitizeName(group)).c_str(),
                                            ";Systematic source;Uncertainty / pol0 (%)",
                                            3, 0.5, 3.5);
    hPol0Frac->SetDirectory(nullptr);
    hPol0Frac->SetStats(false);
    hPol0Frac->GetXaxis()->SetBinLabel(1, "Selection");
    hPol0Frac->GetXaxis()->SetBinLabel(2, "Absorption");
    hPol0Frac->GetXaxis()->SetBinLabel(3, "Total");
    hPol0Frac->SetFillColor(kOrange - 3);
    hPol0Frac->SetLineColor(kBlack);
    hPol0Frac->SetLineWidth(2);
    const std::array<double, 3> pol0Sources = {pol0SelectionSys, pol0AbsorptionSys, pol0TotalSys};
    double yMax = 0.0;
    if (pol0Nominal > 0.0 && std::isfinite(pol0Nominal)) {
        for (int is = 0; is < static_cast<int>(pol0Sources.size()); ++is) {
            const double frac = 100.0 * std::abs(pol0Sources[is]) / pol0Nominal;
            hPol0Frac->SetBinContent(is + 1, frac);
            yMax = std::max(yMax, frac);
        }
    }
    hPol0Frac->GetYaxis()->SetRangeUser(0.0, yMax > 0.0 ? 1.25 * yMax : 1.0);
    auto cPol0 = std::make_unique<TCanvas>(("c_matter_antimatter_ratio_pol0_syst_fraction_" + SanitizeName(group)).c_str(),
                                           ("c_matter_antimatter_ratio_pol0_syst_fraction_" + SanitizeName(group)).c_str(),
                                           900, 700);
    cPol0->SetLeftMargin(0.12);
    cPol0->SetBottomMargin(0.12);
    cPol0->SetGrid(false, false);
    cPol0->SetTicks(1, 1);
    hPol0Frac->Draw("HIST");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.038);
    text.DrawLatex(0.16, 0.86, (group + " antimatter/matter ratio pol0").c_str());
    if (pol0) text.DrawLatex(0.16, 0.81, Form("pol0 = %.4g", pol0->GetParameter(0)));
    TLegend leg(0.56, 0.70, 0.88, 0.86);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.AddEntry(hPol0Frac.get(), "Source fraction", "f");
    leg.Draw("SAME");
    outDir->cd();
    hPol0Frac->Write(hPol0Frac->GetName(), TObject::kOverwrite);
    cPol0->Write(cPol0->GetName(), TObject::kOverwrite);
    cPol0->SaveAs((pdfDir / (std::string(cPol0->GetName()) + ".pdf")).string().c_str());
}

void DrawMatterAntimatterRatioCanvas(TH1D *hRatio,
                                     TH1D *hRatioSys,
                                     TF1 *pol0,
                                     const std::string &group,
                                     const PlotLabelConfig &labels,
                                     TDirectory *outDir,
                                     const std::filesystem::path &pdfDir) {
    if (!hRatio || !outDir) return;
    auto c = std::make_unique<TCanvas>(("c_matter_antimatter_ratio_" + SanitizeName(group)).c_str(),
                                       ("c_matter_antimatter_ratio_" + SanitizeName(group)).c_str(),
                                       960,
                                       760);
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.12);
    c->SetTicks(1, 1);
    hRatio->SetMarkerStyle(20);
    hRatio->SetMarkerColor(kBlack);
    hRatio->SetLineColor(kBlack);
    hRatio->SetTitle(";#it{p}_{T} (GeV/#it{c});Antimatter / matter");
    double ymin = std::numeric_limits<double>::max();
    double ymax = -std::numeric_limits<double>::max();
    for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
        const double y = hRatio->GetBinContent(ib);
        if (y <= 0.0) continue;
        const double eSys = hRatioSys ? std::max(hRatioSys->GetBinError(ib), hRatioSys->GetBinContent(ib)) : 0.0;
        const double e = std::hypot(hRatio->GetBinError(ib), eSys);
        ymin = std::min(ymin, y - e);
        ymax = std::max(ymax, y + e);
    }
    if (ymax > ymin && std::isfinite(ymin) && std::isfinite(ymax)) {
        const double pad = 0.25 * (ymax - ymin);
        hRatio->SetMinimum(std::max(0.0, ymin - pad));
        hRatio->SetMaximum(ymax + pad);
    } else {
        hRatio->SetMinimum(0.5);
        hRatio->SetMaximum(1.5);
    }
    hRatio->Draw("E1 X0");
    std::vector<std::unique_ptr<TBox>> sysBoxes;
    TBox *legendSysBox = nullptr;
    if (hRatioSys) {
        for (int ib = 1; ib <= hRatioSys->GetNbinsX(); ++ib) {
            const double x = hRatioSys->GetXaxis()->GetBinCenter(ib);
            const double y = hRatio->GetBinContent(ib);
            const double ex = 0.5 * hRatioSys->GetXaxis()->GetBinWidth(ib);
            const double ey = std::max(hRatioSys->GetBinError(ib), hRatioSys->GetBinContent(ib));
            if (y <= 0.0 || ey <= 0.0) continue;
            auto box = std::make_unique<TBox>(x - ex, y - ey, x + ex, y + ey);
            box->SetFillStyle(0);
            box->SetLineColor(kRed + 1);
            box->SetLineStyle(2);
            box->SetLineWidth(2);
            box->Draw("SAME");
            if (!legendSysBox) legendSysBox = box.get();
            sysBoxes.push_back(std::move(box));
        }
    }
    if (pol0) {
        pol0->SetLineColor(kBlue + 1);
        pol0->SetLineWidth(2);
        pol0->Draw("SAME");
    }
    hRatio->Draw("E1 X0 SAME");
    TLegend leg(0.58, 0.70, 0.88, 0.86);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.AddEntry(hRatio, "Stat.", "lep");
    if (legendSysBox) leg.AddEntry(legendSysBox, "Syst.", "l");
    if (pol0) leg.AddEntry(pol0, "pol0", "l");
    leg.Draw("SAME");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.038);
    text.DrawLatex(0.18, 0.86, labels.period.c_str());
    text.DrawLatex(0.18, 0.81, labels.collisionSystem.c_str());
    text.DrawLatex(0.18, 0.76, group.c_str());
    if (pol0) {
        const double chi2Ndf = pol0->GetNDF() > 0
                                   ? pol0->GetChisquare() / static_cast<double>(pol0->GetNDF())
                                   : 0.0;
        text.DrawLatex(0.18, 0.71, Form("pol0 #chi^{2}/ndf = %.2f", chi2Ndf));
    }
    outDir->cd();
    c->Write(c->GetName(), TObject::kOverwrite);
    std::filesystem::create_directories(pdfDir);
    c->SaveAs((pdfDir / (std::string(c->GetName()) + ".pdf")).string().c_str());
}

RatioPol0TrialResult DrawGlobalRatioPol0Trials(
    TH1D *hRatioVsCent,
    const std::map<int, RatioTrialMap> &localTrialsByCentBin,
    double gaussMaxChi2Ndf,
    TDirectory *outDir,
    const std::filesystem::path &pdfDir) {
    RatioPol0TrialResult result;
    if (!hRatioVsCent || !outDir) return result;

    RatioTrialMap commonKeys;
    int populatedBins = 0;
    for (int ib = 1; ib <= hRatioVsCent->GetNbinsX(); ++ib) {
        if (!(hRatioVsCent->GetBinContent(ib) > 0.0)) continue;
        const auto itCent = localTrialsByCentBin.find(ib);
        if (itCent == localTrialsByCentBin.end() || itCent->second.empty()) continue;
        if (commonKeys.empty()) {
            commonKeys = itCent->second;
        } else {
            for (auto it = commonKeys.begin(); it != commonKeys.end();) {
                if (itCent->second.find(it->first) == itCent->second.end()) it = commonKeys.erase(it);
                else ++it;
            }
        }
        ++populatedBins;
    }
    if (populatedBins < 2 || commonKeys.empty()) {
        std::cerr << "[Warn] Ratio: insufficient coherent centrality trials for global pol0"
                  << " (populated bins=" << populatedBins << ")" << std::endl;
        return result;
    }

    std::vector<double> values;
    values.reserve(commonKeys.size());
    auto hTrial = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatioVsCent->Clone("h_tmp_ratio_global_pol0_trial")));
    hTrial->SetDirectory(nullptr);
    int trialIndex = 0;
    for (const auto &common : commonKeys) {
        hTrial->Reset("ICES");
        bool complete = true;
        for (int ib = 1; ib <= hRatioVsCent->GetNbinsX(); ++ib) {
            if (!(hRatioVsCent->GetBinContent(ib) > 0.0)) continue;
            const auto itCent = localTrialsByCentBin.find(ib);
            if (itCent == localTrialsByCentBin.end()) {
                complete = false;
                break;
            }
            const auto itValue = itCent->second.find(common.first);
            if (itValue == itCent->second.end()) {
                complete = false;
                break;
            }
            hTrial->SetBinContent(ib, itValue->second);
            hTrial->SetBinError(ib, std::max(1e-12, hRatioVsCent->GetBinError(ib)));
        }
        if (!complete) continue;
        TF1 fit(("f_tmp_ratio_global_pol0_trial_" + std::to_string(trialIndex++)).c_str(), "pol0",
                hRatioVsCent->GetXaxis()->GetXmin(), hRatioVsCent->GetXaxis()->GetXmax());
        const TFitResultPtr fitResult = hTrial->Fit(&fit, "QI0S");
        const double value = fit.GetParameter(0);
        if (static_cast<int>(fitResult) == 0 && value > 0.0 && std::isfinite(value)) {
            result.valuesByKey[common.first] = value;
            values.push_back(value);
        }
    }

    TF1 nominalFit("f_tmp_ratio_global_pol0_nominal", "pol0",
                   hRatioVsCent->GetXaxis()->GetXmin(), hRatioVsCent->GetXaxis()->GetXmax());
    hRatioVsCent->Fit(&nominalFit, "QI0");
    auto hist = MakeValueDistribution("h_matter_antimatter_ratio_global_pol0_trails",
                                      "Global pol0 antimatter / matter",
                                      values,
                                      nominalFit.GetParameter(0),
                                      std::abs(nominalFit.GetParError(0)));
    result.sigma = DrawGaussianToyDistribution(hist.get(), nominalFit.GetParameter(0),
                                                std::abs(nominalFit.GetParError(0)),
                                                gaussMaxChi2Ndf,
                                                "c_matter_antimatter_ratio_global_pol0_trails",
                                                "Global pol0 antimatter / matter",
                                                "Coherent trials across centrality",
                                                outDir, pdfDir);
    return result;
}

RatioAbsorptionPol0Result DrawGlobalRatioAbsorptionScan(
    TH1D *hRatioVsCent,
    const std::map<int, RatioTrialMap> &localAbsorptionByCentBin,
    double absorptionLength,
    TDirectory *outDir,
    const std::filesystem::path &pdfDir) {
    RatioAbsorptionPol0Result result;
    if (!hRatioVsCent || !outDir) return result;
    RatioTrialMap commonLabels;
    int populatedBins = 0;
    for (int ib = 1; ib <= hRatioVsCent->GetNbinsX(); ++ib) {
        if (!(hRatioVsCent->GetBinContent(ib) > 0.0)) continue;
        const auto itCent = localAbsorptionByCentBin.find(ib);
        if (itCent == localAbsorptionByCentBin.end() || itCent->second.empty()) continue;
        if (commonLabels.empty()) {
            commonLabels = itCent->second;
        } else {
            for (auto it = commonLabels.begin(); it != commonLabels.end();) {
                if (itCent->second.find(it->first) == itCent->second.end()) it = commonLabels.erase(it);
                else ++it;
            }
        }
        ++populatedBins;
    }
    if (populatedBins < 2 || commonLabels.empty()) return result;

    auto hScan = std::make_unique<TH1D>("h_matter_antimatter_ratio_global_pol0_absorption_scan",
                                        ";Absorption cross-section assumption;Global pol0 antimatter / matter",
                                        static_cast<int>(commonLabels.size()), 0.5,
                                        static_cast<double>(commonLabels.size()) + 0.5);
    hScan->SetDirectory(nullptr);
    hScan->SetStats(false);
    double minValue = std::numeric_limits<double>::max();
    double maxValue = -std::numeric_limits<double>::max();
    int iv = 0;
    for (const auto &label : commonLabels) {
        auto hTrial = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatioVsCent->Clone("h_tmp_ratio_global_absorption")));
        hTrial->SetDirectory(nullptr);
        hTrial->Reset("ICES");
        bool complete = true;
        for (int ib = 1; ib <= hRatioVsCent->GetNbinsX(); ++ib) {
            if (!(hRatioVsCent->GetBinContent(ib) > 0.0)) continue;
            const auto itCent = localAbsorptionByCentBin.find(ib);
            if (itCent == localAbsorptionByCentBin.end()) {
                complete = false;
                break;
            }
            const auto itValue = itCent->second.find(label.first);
            if (itValue == itCent->second.end()) {
                complete = false;
                break;
            }
            hTrial->SetBinContent(ib, itValue->second);
            hTrial->SetBinError(ib, std::max(1e-12, hRatioVsCent->GetBinError(ib)));
        }
        if (!complete) continue;
        TF1 fit(("f_tmp_ratio_global_absorption_" + std::to_string(iv)).c_str(), "pol0",
                hRatioVsCent->GetXaxis()->GetXmin(), hRatioVsCent->GetXaxis()->GetXmax());
        const TFitResultPtr fitResult = hTrial->Fit(&fit, "QI0S");
        const double value = fit.GetParameter(0);
        if (static_cast<int>(fitResult) != 0 || !std::isfinite(value)) continue;
        ++iv;
        hScan->SetBinContent(iv, value);
        hScan->GetXaxis()->SetBinLabel(iv, label.first.c_str());
        result.valuesByLabel[label.first] = value;
        minValue = std::min(minValue, value);
        maxValue = std::max(maxValue, value);
    }
    const double length = absorptionLength > 0.0 ? absorptionLength : 0.5;
    if (maxValue >= minValue && std::isfinite(minValue) && std::isfinite(maxValue)) {
        result.sigma = length * (maxValue - minValue);
    }
    auto c = std::make_unique<TCanvas>("c_matter_antimatter_ratio_global_pol0_absorption_scan",
                                       "c_matter_antimatter_ratio_global_pol0_absorption_scan", 900, 700);
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.14);
    hScan->SetLineColor(kAzure + 2);
    hScan->SetLineWidth(2);
    hScan->SetMarkerStyle(20);
    hScan->Draw("HIST P");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.038);
    text.DrawLatex(0.18, 0.86, Form("Global absorption syst. = %.4g", result.sigma));
    outDir->cd();
    hScan->Write(hScan->GetName(), TObject::kOverwrite);
    c->Write(c->GetName(), TObject::kOverwrite);
    std::filesystem::create_directories(pdfDir);
    c->SaveAs((pdfDir / "c_matter_antimatter_ratio_global_pol0_absorption_scan.pdf").string().c_str());
    return result;
}

void DrawRatioVsCentralityPublicationCanvas(TH1D *hStat,
                                            TH1D *hSys,
                                            TF1 *globalPol0,
                                            double globalSyst,
                                            const PlotLabelConfig &labels,
                                            TDirectory *outDir,
                                            const std::filesystem::path &pdfDir) {
    if (!hStat || !globalPol0 || !outDir) return;
    const double xMin = hStat->GetXaxis()->GetXmin();
    const double xMax = hStat->GetXaxis()->GetXmax();
    const double ratio = globalPol0->GetParameter(0);
    const double stat = std::abs(globalPol0->GetParError(0));
    const double chi2Ndf = globalPol0->GetNDF() > 0
                               ? globalPol0->GetChisquare() / static_cast<double>(globalPol0->GetNDF())
                               : 0.0;

    auto graph = std::make_unique<TGraphErrors>();
    graph->SetName("g_matter_antimatter_ratio_vs_centrality_stat");
    std::vector<std::unique_ptr<TBox>> sysBoxes;
    TBox *legendSys = nullptr;
    double yMin = std::min(1.0, ratio - stat - globalSyst);
    double yMax = std::max(1.0, ratio + stat + globalSyst);
    for (int ib = 1; ib <= hStat->GetNbinsX(); ++ib) {
        const double y = hStat->GetBinContent(ib);
        if (!(y > 0.0) || !std::isfinite(y)) continue;
        const int ip = graph->GetN();
        graph->SetPoint(ip, hStat->GetBinCenter(ib), y);
        graph->SetPointError(ip, 0.0, hStat->GetBinError(ib));
        const double syst = hSys ? std::max(std::abs(hSys->GetBinContent(ib)), std::abs(hSys->GetBinError(ib))) : 0.0;
        yMin = std::min(yMin, y - std::hypot(hStat->GetBinError(ib), syst));
        yMax = std::max(yMax, y + std::hypot(hStat->GetBinError(ib), syst));
        if (syst > 0.0) {
            const double halfWidth = 0.11 * hStat->GetBinWidth(ib);
            auto box = std::make_unique<TBox>(hStat->GetBinCenter(ib) - halfWidth, y - syst,
                                              hStat->GetBinCenter(ib) + halfWidth, y + syst);
            box->SetFillColorAlpha(kGray + 1, 0.35);
            box->SetLineColor(kGray + 2);
            box->SetLineWidth(1);
            if (!legendSys) legendSys = box.get();
            sysBoxes.push_back(std::move(box));
        }
    }
    const double span = std::max(0.12, yMax - yMin);
    yMin = std::max(0.0, yMin - 0.20 * span);
    yMax += 0.20 * span;
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.25);
    graph->SetLineWidth(2);

    auto c = std::make_unique<TCanvas>("c_matter_antimatter_ratio_vs_centrality",
                                       "c_matter_antimatter_ratio_vs_centrality", 900, 720);
    c->SetLeftMargin(0.145);
    c->SetRightMargin(0.035);
    c->SetBottomMargin(0.155);
    c->SetTopMargin(0.045);
    c->SetTicks(1, 1);
    TH1D frame("h_matter_antimatter_ratio_vs_centrality_frame", "", 90, xMin, xMax);
    frame.SetStats(false);
    frame.SetMinimum(yMin);
    frame.SetMaximum(yMax);
    frame.GetXaxis()->SetTitle("Centrality (%)");
    frame.GetYaxis()->SetTitle("{}^{3}_{#bar{#Lambda}}#bar{H} / {}^{3}_{#Lambda}H");
    frame.GetXaxis()->SetTitleSize(0.050);
    frame.GetYaxis()->SetTitleSize(0.046);
    frame.GetXaxis()->SetTitleOffset(0.96);
    frame.GetYaxis()->SetTitleOffset(1.18);
    frame.Draw("AXIS");
    TLine unity(xMin, 1.0, xMax, 1.0);
    unity.SetLineColor(kGray + 2);
    unity.SetLineStyle(7);
    unity.SetLineWidth(2);
    unity.Draw("SAME");
    TBox fitBand(xMin, ratio - stat, xMax, ratio + stat);
    fitBand.SetFillColorAlpha(kAzure - 9, 0.45);
    fitBand.SetLineColor(kAzure - 9);
    fitBand.Draw("SAME");
    globalPol0->SetLineColor(kAzure + 2);
    globalPol0->SetLineWidth(3);
    globalPol0->Draw("SAME");
    for (auto &box : sysBoxes) box->Draw("SAME");
    graph->Draw("PZ SAME");
    frame.Draw("AXIS SAME");

    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.045);
    label.DrawLatex(0.18, 0.91, "#bf{ALICE} Work in Progress");
    label.SetTextSize(0.036);
    const std::string collision = labels.collisionSystem +
                                  (labels.collisionEnergy.empty() ? "" : ", " + labels.collisionEnergy);
    label.DrawLatex(0.18, 0.852, collision.c_str());
    const bool mergedRun3 = labels.period.find("LHC23") != std::string::npos &&
                            labels.period.find("LHC24") != std::string::npos &&
                            labels.period.find("LHC25") != std::string::npos;
    label.DrawLatex(0.18, 0.802, mergedRun3 ? "LHC23 + LHC24 + LHC25" : labels.period.c_str());
    label.DrawLatex(0.18, 0.754, "{}^{3}_{#Lambda}H #rightarrow {}^{3}He + #pi^{-} + c.c.");

    TLegend leg(0.55, 0.765, 0.93, 0.92);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextSize(0.030);
    leg.SetNColumns(2);
    leg.AddEntry(graph.get(), "Data (stat.)", "lep");
    if (legendSys) leg.AddEntry(legendSys, "Syst. uncertainty", "f");
    leg.AddEntry(globalPol0, "Global pol0 fit", "l");
    leg.AddEntry(&fitBand, "Fit stat. band", "f");
    leg.AddEntry(&unity, "Unity", "l");
    leg.Draw("SAME");

    TPaveText resultBox(0.18, 0.20, 0.56, 0.355, "NDC");
    resultBox.SetBorderSize(0);
    resultBox.SetFillStyle(0);
    resultBox.SetTextAlign(12);
    resultBox.SetTextSize(0.035);
    resultBox.AddText(Form("R_{#bar{H}/H} = %.3f #pm %.3f (stat.)", ratio, stat));
    resultBox.AddText(Form("#kern[0.15]{ }#pm %.3f (syst.)", globalSyst));
    resultBox.AddText(Form("#chi^{2}/NDF = %.2f,  p = %.3f", chi2Ndf, globalPol0->GetProb()));
    resultBox.Draw("SAME");

    outDir->cd();
    graph->Write(graph->GetName(), TObject::kOverwrite);
    c->Write(c->GetName(), TObject::kOverwrite);
    std::filesystem::create_directories(pdfDir);
    c->SaveAs((pdfDir / "c_matter_antimatter_ratio_vs_centrality.pdf").string().c_str());
}

} // namespace
} // namespace UnifiedAnalysis
