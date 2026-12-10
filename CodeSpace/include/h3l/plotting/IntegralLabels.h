#pragma once

#include "h3l/fitting/SpectrumFunctions.h"

namespace UnifiedAnalysis {

inline std::unique_ptr<TPaveText> MakeIntegralLabelBox(const IntegralYieldInput &input,
                                                       const IntegralYieldConfig &cfg,
                                                       double x1,
                                                       double y1,
                                                       double x2,
                                                       double y2) {
    auto text = std::make_unique<TPaveText>(x1, y1, x2, y2, "NDC");
    text->SetBorderSize(0);
    text->SetFillStyle(0);
    text->SetTextAlign(12);
    text->SetTextFont(42);
    text->SetTextSize(0.035);
    if (!cfg.performanceLabel.empty() || cfg.usePerformanceLabel) {
        text->AddText((cfg.usePerformanceLabel ? cfg.performanceLabel : "ALICE").c_str());
    }
    if (!cfg.collisionSystem.empty() || !cfg.collisionEnergy.empty()) {
        text->AddText((cfg.collisionSystem + " " + cfg.collisionEnergy).c_str());
    }
    if (!cfg.period.empty() || !cfg.periodMark.empty()) {
        text->AddText((cfg.period + " " + cfg.periodMark).c_str());
    }
    const std::string decay = BuildIntegralDecayString(cfg.isMatter);
    if (!decay.empty()) {
        text->AddText(decay.c_str());
    }
    text->AddText(Form("Centrality %.0f-%.0f%%", input.cenMin, input.cenMax));
    return text;
}

} // namespace UnifiedAnalysis
