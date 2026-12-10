#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

void IntegratedYieldStudy::SelectionTrials() {
    // Corrected-count trail systematic: independent random draw in each measured pT bin.
    std::vector<double> trailIntegrals;
    if (cfg.doSystematics && !input.trailCorrectedValuesByBin.empty() && cfg.nTrailsForIntegralSyst > 0) {
        std::mt19937 rng(static_cast<unsigned>(randomSeed));
        const int barLen = 20;
        for (int it = 0; it < cfg.nTrailsForIntegralSyst; ++it) {
            auto hTrial = std::unique_ptr<TH1D>(static_cast<TH1D *>(h->Clone(("h_trial_" + input.groupTag).c_str())));
            hTrial->SetDirectory(nullptr);
            for (int ib = 1; ib <= hTrial->GetNbinsX(); ++ib) {
                const size_t idx = static_cast<size_t>(ib - 1);
                if (idx < input.trailCorrectedValuesByBin.size()) {
                    const auto &vals = input.trailCorrectedValuesByBin[idx];
                    if (!vals.empty()) {
                        std::uniform_int_distribution<size_t> pick(0, vals.size() - 1);
                        hTrial->SetBinContent(ib, vals[pick(rng)]);
                    }
                }
            }
            auto f = BuildSpectrumFunction(usedNominalName, input.groupTag + "_trail_" + std::to_string(it), activeFitFuncParameters);
            if (!f) continue;
            SeedFitParametersFromReference(f.get(), out.fNominal.get());
            const SpectrumFunctionConfig trailParCfg =
                ResolveSpectrumFunctionConfig(usedNominalName, activeFitFuncParameters);
            SeedSpectrumNormFromHistogram(hTrial.get(),
                                          f.get(),
                                          usedNominalName,
                                          trailParCfg,
                                          fitMin,
                                          fitMax);
            if (!FitHistogramWithFunction(hTrial.get(), f.get(), fitMin, fitMax)) continue;
            trailIntegrals.push_back(ComputeHybridIntegral(hTrial.get(), f.get(), cfg, measuredEdges));

            const int filled = static_cast<int>(std::round(static_cast<double>(it + 1) /
                                                           static_cast<double>(cfg.nTrailsForIntegralSyst) * barLen));
            std::string bar(static_cast<size_t>(std::max(0, filled)), '<');
            std::cout << "\r[Info] Integral " << input.groupTag
                      << " trails " << (it + 1) << "/" << cfg.nTrailsForIntegralSyst
                      << " " << bar << std::flush;
        }
        std::cout << std::endl;
    } else {
        std::cout << "[Info] Integral " << input.groupTag
                  << " trails skipped (systematics disabled, empty inputs, or nTrails<=0)" << std::endl;
    }

    if (!trailIntegrals.empty()) {
        const auto [trailRawMean, trailRawRms] = ComputeMeanRms(trailIntegrals);
        const double trailQuantileSigma = ComputeQuantileHalfWidth(trailIntegrals, 0.16, 0.84);
        double trailWindowSigma = trailQuantileSigma;
        if (!(std::isfinite(trailWindowSigma) && trailWindowSigma > 0.0)) {
            trailWindowSigma = trailRawRms;
        }
        if (!(std::isfinite(trailWindowSigma) && trailWindowSigma > 0.0)) {
            trailWindowSigma = std::max({std::abs(yStat), 0.02 * std::abs(yNom), 1e-12});
        }
        const double trailWindowMin = yNom - 5.0 * trailWindowSigma;
        const double trailWindowMax = yNom + 5.0 * trailWindowSigma;
        std::vector<double> trailIntegralsForRms;
        trailIntegralsForRms.reserve(trailIntegrals.size());
        int trailRejectedByWindow = 0;
        for (double v : trailIntegrals) {
            if (!std::isfinite(v)) continue;
            if (v >= trailWindowMin && v <= trailWindowMax) {
                trailIntegralsForRms.push_back(v);
            } else {
                ++trailRejectedByWindow;
            }
        }
        if (trailIntegralsForRms.empty()) {
            trailIntegralsForRms = trailIntegrals;
            trailRejectedByWindow = 0;
        }
        const auto [trailShownMean, trailShownRms] = ComputeMeanRms(trailIntegralsForRms);
        double vMin = std::max(0.0, trailWindowMin);
        double vMax = trailWindowMax;
        if (!(vMax > vMin)) {
            std::tie(vMin, vMax) = ComputeRobustDisplayRange(trailIntegralsForRms,
                                                             yNom,
                                                             std::max(1e-12, yStat),
                                                             0.01,
                                                             0.99);
            vMin = std::max(0.0, vMin);
        }
        out.hIntegralTrailDist = std::make_unique<TH1D>(("h_integral_trails_" + input.groupTag).c_str(),
                                                        ";Integrated yield;Entries",
                                                        60,
                                                        vMin,
                                                        vMax);
        out.hIntegralTrailDist->SetDirectory(nullptr);
        out.hIntegralTrailDist->SetStats(false);
        out.hIntegralTrailDist->GetXaxis()->SetRangeUser(vMin, vMax);
        for (double v : trailIntegralsForRms) out.hIntegralTrailDist->Fill(v);

        out.cTrails = std::make_unique<TCanvas>(("c_integral_trails_" + input.groupTag).c_str(), "", 900, 700);
        out.cTrails->cd();
        out.hIntegralTrailDist->SetLineColor(kBlack);
        out.hIntegralTrailDist->SetLineWidth(2);
        out.hIntegralTrailDist->Draw("HIST");

        const double yTopTrail = std::max(1.0, out.hIntegralTrailDist->GetMaximum()) * 1.02;
        TLine *lineStdTrail = new TLine(yNom, 0.0, yNom, yTopTrail);
        lineStdTrail->SetLineColor(kRed + 2);
        lineStdTrail->SetLineWidth(2);
        TBox *bandStdTrail = nullptr;
        if (yStat > 0.0) {
            bandStdTrail = new TBox(std::max(0.0, yNom - yStat), 0.0, yNom + yStat, yTopTrail);
            bandStdTrail->SetFillStyle(3004);
            bandStdTrail->SetFillColor(kOrange - 2);
            bandStdTrail->SetLineColor(kRed + 2);
        }

        std::unique_ptr<TF1> fgausTrail;
        TBox *bandGaussTrail = nullptr;
        double gausMeanTrail = std::numeric_limits<double>::quiet_NaN();
        double gausSigmaTrail = std::numeric_limits<double>::quiet_NaN();
        double gausChi2NdfTrail = std::numeric_limits<double>::infinity();
        bool gausAcceptedTrail = false;
        fgausTrail = std::make_unique<TF1>((input.groupTag + "_f_trails_gaus").c_str(),
                                           "gaus",
                                           out.hIntegralTrailDist->GetXaxis()->GetXmin(),
                                           out.hIntegralTrailDist->GetXaxis()->GetXmax());
        fgausTrail->SetParameters(out.hIntegralTrailDist->GetMaximum(),
                                  out.hIntegralTrailDist->GetMean(),
                                  std::max(out.hIntegralTrailDist->GetRMS(), 1e-9));
        auto fitResTrail = out.hIntegralTrailDist->Fit(fgausTrail.get(), "QSN0");
        gausChi2NdfTrail = ComputeChi2Ndf(fgausTrail.get());
        GaussianUncertaintyDecision gaussDecisionTrail;
        gausAcceptedTrail = AcceptGaussianFit(fitResTrail, fgausTrail.get(),
                                               out.hIntegralTrailDist.get(), cfg.gaussFitMaxChi2Ndf,
                                               &gaussDecisionTrail);
        // Preserve the existing unbinned, shown-window RMS fallback.
        if (!gausAcceptedTrail) gaussDecisionTrail.uncertainty = trailShownRms;
        auto gaussDiagnosticsTrail = MakeGaussianUncertaintyDiagnostics(
            std::string(out.cTrails->GetName()) + "_gaussian_uncertainty", gaussDecisionTrail);
        out.cTrails->GetListOfPrimitives()->Add(gaussDiagnosticsTrail.release());
        std::cout << "[Info] GaussianUncertainty: " << out.cTrails->GetName() << " "
                  << FormatGaussianUncertaintyDecision(gaussDecisionTrail) << std::endl;
        if (static_cast<int>(fitResTrail) == 0 && fgausTrail) {
            fgausTrail->SetLineColor(kGreen + 3);
            fgausTrail->SetLineWidth(2);
            fgausTrail->SetLineStyle(gausAcceptedTrail ? kSolid : kDashed);
            gausMeanTrail = fgausTrail->GetParameter(1);
            gausSigmaTrail = std::abs(fgausTrail->GetParameter(2));
            if (std::isfinite(gausMeanTrail) && std::isfinite(gausSigmaTrail) && gausSigmaTrail > 0.0) {
                bandGaussTrail = new TBox(std::max(0.0, gausMeanTrail - gausSigmaTrail), 0.0, gausMeanTrail + gausSigmaTrail, yTopTrail);
                bandGaussTrail->SetFillStyle(3005);
                bandGaussTrail->SetFillColor(kGreen + 1);
                bandGaussTrail->SetLineColor(kGreen + 3);
            }
        }

        if (bandStdTrail) bandStdTrail->Draw("same");
        if (bandGaussTrail) bandGaussTrail->Draw("same");
        if (fgausTrail && static_cast<int>(fitResTrail) == 0) fgausTrail->DrawCopy("same");
        if (lineStdTrail) lineStdTrail->Draw("same");
        out.hIntegralTrailDist->Draw("HIST SAME");

        auto legTrail = std::make_unique<TLegend>(0.56, 0.70, 0.90, 0.90);
        legTrail->SetBorderSize(0);
        legTrail->SetFillStyle(0);
        legTrail->SetTextFont(42);
        legTrail->AddEntry(out.hIntegralTrailDist.get(), "Trails distribution", "l");
        if (lineStdTrail) legTrail->AddEntry(lineStdTrail, "Std integral", "l");
        if (bandStdTrail) legTrail->AddEntry(bandStdTrail, "Std stat band", "f");
        if (bandGaussTrail) legTrail->AddEntry(bandGaussTrail, "Gauss #pm1#sigma", "f");
        if (fgausTrail && static_cast<int>(fitResTrail) == 0) {
            legTrail->AddEntry(fgausTrail.get(), gausAcceptedTrail ? "Gauss fit" : "Gauss fit rejected", "l");
        }
        legTrail->DrawClone();

        auto paveTrail = std::make_unique<TPaveText>(0.14, 0.64, 0.48, 0.90, "NDC");
        paveTrail->SetBorderSize(0);
        paveTrail->SetFillStyle(0);
        paveTrail->SetTextAlign(12);
        paveTrail->SetTextFont(42);
        paveTrail->AddText(Form("Cen: %.0f-%.0f%%", input.cenMin, input.cenMax));
        if (std::isfinite(gausMeanTrail) && std::isfinite(gausSigmaTrail)) {
            paveTrail->AddText(Form("Gauss #mu = %.3e", gausMeanTrail));
            paveTrail->AddText(Form("Gauss #sigma = %.3e", gausSigmaTrail));
        }
        if (std::isfinite(gausChi2NdfTrail)) {
            paveTrail->AddText(Form("Gauss #chi^{2}/ndf = %.2f (%s)",
                                    gausChi2NdfTrail,
                                    gausAcceptedTrail ? "used" : "RMS used"));
        }
        paveTrail->AddText(("Estimator: " + gaussDecisionTrail.estimator).c_str());
        if (!gausAcceptedTrail) {
            const auto firstReason = gaussDecisionTrail.reason.substr(0, gaussDecisionTrail.reason.find(','));
            paveTrail->AddText(("RMS reason: " + firstReason).c_str());
        }
        paveTrail->AddText(Form("Shown Mean = %.3e", out.hIntegralTrailDist->GetMean()));
        paveTrail->AddText(Form("Raw Mean = %.3e", trailRawMean));
        paveTrail->AddText(Form("Shown RMS = %.3e", out.hIntegralTrailDist->GetRMS()));
        paveTrail->AddText(Form("Raw RMS = %.3e", trailRawRms));
        paveTrail->AddText(Form("Window: std #pm 5#sigma, #sigma=%.3e", trailWindowSigma));
        paveTrail->AddText(Form("Window rejected = %d/%zu", trailRejectedByWindow, trailIntegrals.size()));
        paveTrail->DrawClone();

        if (gausAcceptedTrail && std::isfinite(gausSigmaTrail) && gausSigmaTrail > 0.0) {
            out.systTrails = gausSigmaTrail;
        } else {
            out.systTrails = trailShownRms;
        }
    }
}

} // namespace UnifiedAnalysis::integral_detail
