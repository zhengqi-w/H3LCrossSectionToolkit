#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

void IntegratedYieldStudy::Absorption() {
    // Absorption systematic: each variant rescales all measured bins coherently.
    // Keep the nominal extrapolation shape fixed so this source does not absorb
    // fit-function/extrapolation instabilities from low-statistics spectra.
    struct AbsorptionScanPoint {
        double multiplier;
        std::string label;
        double integral;
    };
    std::vector<AbsorptionScanPoint> absorptionScanPoints;
    if (cfg.doSystematics) {
        for (size_t i = 0; i < input.absorptionVariants.size(); ++i) {
            TH1D *hv = input.absorptionVariants[i];
            if (!hv) continue;
            const std::string label = (i < input.absorptionVariantLabels.size() && !input.absorptionVariantLabels[i].empty())
                                          ? input.absorptionVariantLabels[i]
                                          : ("var_" + std::to_string(i));
            absorptionScanPoints.push_back(AbsorptionScanPoint{
                ExtractAbsorptionMultiplier(label),
                label,
                ComputeHybridIntegral(hv, fNom.get(), cfg, measuredEdges)});
        }
    } else {
        out.systAbsorption = 0.0;
    }

    if (cfg.doSystematics && !absorptionScanPoints.empty()) {
        std::sort(absorptionScanPoints.begin(), absorptionScanPoints.end(), [](const auto &a, const auto &b) {
            if (a.multiplier == b.multiplier) return a.label < b.label;
            return a.multiplier < b.multiplier;
        });
        std::vector<double> absorptionIntegrals;
        absorptionIntegrals.reserve(absorptionScanPoints.size());
        for (const auto &p : absorptionScanPoints) absorptionIntegrals.push_back(p.integral);
        const auto mm = std::minmax_element(absorptionIntegrals.begin(), absorptionIntegrals.end());
        out.systAbsorption = std::max(0.0, cfg.absorptionLength) * (*mm.second - *mm.first);

        out.cAbsorptionYieldScan = std::make_unique<TCanvas>(("c_integral_absorption_scan_" + input.groupTag).c_str(), "", 900, 700);
        out.cAbsorptionYieldScan->cd();
        out.hAbsorptionYieldScan = std::make_unique<TH1D>(("h_integral_absorption_scan_" + input.groupTag).c_str(),
                                                          ";n #times #sigma_{He3};Integrated yield",
                                                          static_cast<int>(absorptionScanPoints.size()),
                                                          0.5,
                                                          static_cast<double>(absorptionScanPoints.size()) + 0.5);
        out.hAbsorptionYieldScan->SetDirectory(nullptr);
        out.hAbsorptionYieldScan->SetStats(false);
        out.hAbsorptionYieldScan->SetFillColor(kAzure - 9);
        out.hAbsorptionYieldScan->SetLineColor(kAzure + 2);
        out.hAbsorptionYieldScan->SetLineWidth(2);
        for (size_t i = 0; i < absorptionScanPoints.size(); ++i) {
            out.hAbsorptionYieldScan->SetBinContent(static_cast<int>(i + 1), absorptionScanPoints[i].integral);
            out.hAbsorptionYieldScan->GetXaxis()->SetBinLabel(static_cast<int>(i + 1), absorptionScanPoints[i].label.c_str());
        }
        out.hAbsorptionYieldScan->Draw("HIST");
        TLatex lab;
        lab.SetNDC();
        lab.SetTextSize(0.035);
        lab.DrawLatex(0.15, 0.88, Form("Absorption syst (max-min) = %.3e", out.systAbsorption));
    }
}

} // namespace UnifiedAnalysis::integral_detail
