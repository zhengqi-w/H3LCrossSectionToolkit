#pragma once

#include "Dependencies.h"
#include "RatioTrials.h"

namespace UnifiedAnalysis { namespace {

void WriteRatioChargeCapture(const RatioCapturedGroup &capture,
                             const std::string &charge,
                             TDirectory *groupDir) {
    if (!groupDir) return;
    TDirectory *chargeDir = groupDir->GetDirectory(charge.c_str());
    if (!chargeDir) chargeDir = groupDir->mkdir(charge.c_str());
    if (!chargeDir) return;
    chargeDir->cd();
    if (capture.hRaw) capture.hRaw->Write("h_raw_counts", TObject::kOverwrite);
    if (capture.hCorrected) capture.hCorrected->Write("h_corrected_counts", TObject::kOverwrite);
    if (!capture.fitFrames.empty()) {
        TDirectory *fitDir = chargeDir->GetDirectory("fit_frames");
        if (!fitDir) fitDir = chargeDir->mkdir("fit_frames");
        if (fitDir) {
            fitDir->cd();
            for (const auto &frame : capture.fitFrames) {
                if (frame) frame->Write(frame->GetName(), TObject::kOverwrite);
            }
        }
    }
}

RatioAbsorptionPol0Result DrawRatioAbsorptionScanQA(TH1D *hRatio,
                                                    TH1D *hRatioAbsSys,
                                                    const std::vector<std::unique_ptr<TH1D>> &matterVars,
                                                    const std::vector<std::unique_ptr<TH1D>> &antiVars,
                                                    const std::vector<std::string> &labels,
                                                    double absorptionLength,
                                                    TF1 *pol0,
                                                    const std::string &group,
                                                    TDirectory *outDir,
                                                    const std::filesystem::path &pdfDir) {
    RatioAbsorptionPol0Result result;
    if (!hRatio || !hRatioAbsSys || !outDir || matterVars.empty() || antiVars.empty()) return result;
    const int nVar = static_cast<int>(std::min({matterVars.size(), antiVars.size(), labels.size()}));
    if (nVar <= 0) return result;
    const double length = absorptionLength > 0.0 ? absorptionLength : 0.5;
    std::filesystem::create_directories(pdfDir);

    for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
        const double nominal = hRatio->GetBinContent(ib);
        if (nominal <= 0.0 || !std::isfinite(nominal)) continue;
        const double x1 = hRatio->GetXaxis()->GetBinLowEdge(ib);
        const double x2 = hRatio->GetXaxis()->GetBinUpEdge(ib);
        const std::string ptTag = "pt_" + SanitizeName(FormatTitleNumber(x1)) + "_" + SanitizeName(FormatTitleNumber(x2));
        auto hScan = std::make_unique<TH1D>(("h_matter_antimatter_ratio_absorption_scan_" + SanitizeName(group) + "_" + ptTag).c_str(),
                                            ";Absorption cross-section assumption;Antimatter / matter", nVar, 0.5, nVar + 0.5);
        hScan->SetDirectory(nullptr);
        hScan->SetStats(false);
        double minRatio = std::numeric_limits<double>::max();
        double maxRatio = -std::numeric_limits<double>::max();
        for (int iv = 0; iv < nVar; ++iv) {
            const double m = matterVars[iv] ? matterVars[iv]->GetBinContent(ib) : 0.0;
            const double a = antiVars[iv] ? antiVars[iv]->GetBinContent(ib) : 0.0;
            const double r = (m > 0.0 && a > 0.0) ? a / m : 0.0;
            hScan->SetBinContent(iv + 1, r);
            hScan->GetXaxis()->SetBinLabel(iv + 1, labels[iv].c_str());
            if (r > 0.0 && std::isfinite(r)) {
                minRatio = std::min(minRatio, r);
                maxRatio = std::max(maxRatio, r);
            }
        }
        const double sys = (maxRatio >= minRatio && std::isfinite(minRatio) && std::isfinite(maxRatio))
                               ? length * (maxRatio - minRatio)
                               : 0.0;
        hRatioAbsSys->SetBinContent(ib, sys);
        hRatioAbsSys->SetBinError(ib, sys);

        auto c = std::make_unique<TCanvas>(("c_matter_antimatter_ratio_absorption_scan_" + SanitizeName(group) + "_" + ptTag).c_str(),
                                           ("c_matter_antimatter_ratio_absorption_scan_" + SanitizeName(group) + "_" + ptTag).c_str(),
                                           900, 700);
        c->SetLeftMargin(0.14);
        c->SetBottomMargin(0.14);
        hScan->SetLineColor(kAzure + 2);
        hScan->SetLineWidth(2);
        hScan->SetMarkerStyle(20);
        hScan->SetMarkerColor(kAzure + 2);
        const double yLow = std::min(nominal - std::abs(hRatio->GetBinError(ib)), minRatio);
        const double yHigh = std::max(nominal + std::abs(hRatio->GetBinError(ib)), maxRatio);
        if (std::isfinite(yLow) && std::isfinite(yHigh) && yHigh > yLow) {
            const double pad = 0.25 * (yHigh - yLow);
            hScan->SetMinimum(std::max(0.0, yLow - pad));
            hScan->SetMaximum(yHigh + pad);
        }
        hScan->Draw("HIST P");
        TBox statBand(0.5, nominal - hRatio->GetBinError(ib), nVar + 0.5, nominal + hRatio->GetBinError(ib));
        statBand.SetFillColorAlpha(kGray + 1, 0.18);
        statBand.SetLineColor(kGray + 2);
        statBand.SetLineStyle(2);
        statBand.Draw("SAME");
        TBox sysBand(0.5, nominal - sys, nVar + 0.5, nominal + sys);
        sysBand.SetFillStyle(0);
        sysBand.SetLineColor(kOrange + 7);
        sysBand.SetLineStyle(2);
        sysBand.SetLineWidth(2);
        sysBand.Draw("SAME");
        hScan->Draw("HIST P SAME");
        TLine line(0.5, nominal, nVar + 0.5, nominal);
        line.SetLineColor(kBlack);
        line.SetLineStyle(2);
        line.SetLineWidth(2);
        line.Draw("SAME");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.038);
        text.DrawLatex(0.18, 0.86, Form("%s, %.2g < #it{p}_{T} < %.2g", group.c_str(), x1, x2));
        text.DrawLatex(0.18, 0.81, Form("Abs. syst. = %.4g (#times %.2g envelope)", sys, length));
        TLegend leg(0.56, 0.70, 0.88, 0.86);
        leg.SetBorderSize(0);
        leg.SetFillStyle(0);
        leg.AddEntry(hScan.get(), "Absorption scan", "lp");
        leg.AddEntry(&statBand, "Stat. band", "f");
        leg.AddEntry(&sysBand, "Abs. syst.", "l");
        leg.Draw("SAME");
        outDir->cd();
        hScan->Write(hScan->GetName(), TObject::kOverwrite);
        c->Write(c->GetName(), TObject::kOverwrite);
        c->SaveAs((pdfDir / (std::string(c->GetName()) + ".pdf")).string().c_str());
    }

    if (!pol0) return result;
    auto hPol0Scan = std::make_unique<TH1D>(("h_matter_antimatter_ratio_pol0_absorption_scan_" + SanitizeName(group)).c_str(),
                                            ";Absorption cross-section assumption;Antimatter / matter pol0", nVar, 0.5, nVar + 0.5);
    hPol0Scan->SetDirectory(nullptr);
    hPol0Scan->SetStats(false);
    double minPol0 = std::numeric_limits<double>::max();
    double maxPol0 = -std::numeric_limits<double>::max();
    for (int iv = 0; iv < nVar; ++iv) {
        auto hVarRatio = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatio->Clone(("h_tmp_abs_ratio_" + std::to_string(iv)).c_str())));
        hVarRatio->SetDirectory(nullptr);
        hVarRatio->Reset("ICES");
        for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
            const double m = matterVars[iv] ? matterVars[iv]->GetBinContent(ib) : 0.0;
            const double a = antiVars[iv] ? antiVars[iv]->GetBinContent(ib) : 0.0;
            const double r = (m > 0.0 && a > 0.0) ? a / m : 0.0;
            hVarRatio->SetBinContent(ib, r);
            hVarRatio->SetBinError(ib, std::max(hRatio->GetBinError(ib), 1e-12));
        }
        TF1 fit(("f_tmp_abs_pol0_" + std::to_string(iv)).c_str(), "pol0", hRatio->GetXaxis()->GetXmin(), hRatio->GetXaxis()->GetXmax());
        hVarRatio->Fit(&fit, "QI0");
        const double v = fit.GetParameter(0);
        hPol0Scan->SetBinContent(iv + 1, v);
        hPol0Scan->GetXaxis()->SetBinLabel(iv + 1, labels[iv].c_str());
        if (std::isfinite(v)) {
            minPol0 = std::min(minPol0, v);
            maxPol0 = std::max(maxPol0, v);
            result.valuesByLabel[labels[iv]] = v;
        }
    }
    const double pol0AbsSys = (maxPol0 >= minPol0 && std::isfinite(minPol0) && std::isfinite(maxPol0))
                                  ? length * (maxPol0 - minPol0)
                                  : 0.0;
    auto cPol0 = std::make_unique<TCanvas>(("c_matter_antimatter_ratio_pol0_absorption_scan_" + SanitizeName(group)).c_str(),
                                           ("c_matter_antimatter_ratio_pol0_absorption_scan_" + SanitizeName(group)).c_str(),
                                           900, 700);
    cPol0->SetLeftMargin(0.14);
    cPol0->SetBottomMargin(0.14);
    hPol0Scan->SetLineColor(kAzure + 2);
    hPol0Scan->SetLineWidth(2);
    hPol0Scan->SetMarkerStyle(20);
    hPol0Scan->SetMarkerColor(kAzure + 2);
    const double nominal = pol0->GetParameter(0);
    const double stat = std::abs(pol0->GetParError(0));
    const double yLow = std::min(nominal - stat, minPol0);
    const double yHigh = std::max(nominal + stat, maxPol0);
    if (std::isfinite(yLow) && std::isfinite(yHigh) && yHigh > yLow) {
        const double pad = 0.25 * (yHigh - yLow);
        hPol0Scan->SetMinimum(std::max(0.0, yLow - pad));
        hPol0Scan->SetMaximum(yHigh + pad);
    }
    hPol0Scan->Draw("HIST P");
    TBox statBand(0.5, nominal - stat, nVar + 0.5, nominal + stat);
    statBand.SetFillColorAlpha(kGray + 1, 0.18);
    statBand.SetLineColor(kGray + 2);
    statBand.SetLineStyle(2);
    statBand.Draw("SAME");
    TBox absBand(0.5, nominal - pol0AbsSys, nVar + 0.5, nominal + pol0AbsSys);
    absBand.SetFillStyle(0);
    absBand.SetLineColor(kOrange + 7);
    absBand.SetLineStyle(2);
    absBand.SetLineWidth(2);
    absBand.Draw("SAME");
    hPol0Scan->Draw("HIST P SAME");
    TLine line(0.5, nominal, nVar + 0.5, nominal);
    line.SetLineColor(kBlack);
    line.SetLineStyle(2);
    line.SetLineWidth(2);
    line.Draw("SAME");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.038);
    text.DrawLatex(0.18, 0.86, group.c_str());
    text.DrawLatex(0.18, 0.81, Form("pol0 abs. syst. = %.4g (#times %.2g envelope)", pol0AbsSys, length));
    TLegend leg(0.56, 0.70, 0.88, 0.86);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.AddEntry(hPol0Scan.get(), "pol0 scan", "lp");
    leg.AddEntry(&statBand, "Stat. band", "f");
    leg.AddEntry(&absBand, "Abs. syst.", "l");
    leg.Draw("SAME");
    outDir->cd();
    hPol0Scan->Write(hPol0Scan->GetName(), TObject::kOverwrite);
    cPol0->Write(cPol0->GetName(), TObject::kOverwrite);
    cPol0->SaveAs((pdfDir / (std::string(cPol0->GetName()) + ".pdf")).string().c_str());
    result.sigma = pol0AbsSys;
    return result;
}

} // namespace
} // namespace UnifiedAnalysis
