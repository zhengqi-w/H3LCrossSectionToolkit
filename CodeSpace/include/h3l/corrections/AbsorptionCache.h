#pragma once

#include "h3l/corrections/CorrectionInputs.h"

namespace UnifiedAnalysis {

inline PtCtAbsorptionCache BuildPtCtAbsorptionCache(const BinningCorrectionConfig &cfg,
                                                    const std::string &absorptionFile) {
    PtCtAbsorptionCache cache;
    if (cfg.ptBins.size() < 2 || cfg.ctBinsByPt.size() != cfg.ptBins.size() - 1 || absorptionFile.empty()) {
        return cache;
    }

    auto chain = MakeChainFromFileForCorrection(absorptionFile, cfg.absorptionTree);
    ROOT::RDataFrame rdfBase(*chain);
    auto calc = Absorption::PtAbsorptionCalculator(&rdfBase, cfg.ptBins, cfg.ctBinsByPt, cfg.originalCtaoAbsorption);
    calc.Calculate();

    const std::string key = (cfg.isMatter == "matter") ? "matter"
                          : (cfg.isMatter == "antimatter") ? "antimatter"
                          : "both";
    const auto eff = calc.GetAbsorptionEfficiency(key);

    cache.ptBins = cfg.ptBins;
    cache.valuesByPt = eff.first;
    for (auto &row : cache.valuesByPt) {
        for (double &v : row) {
            if (v <= 0.0) v = 1.0;
        }
    }
    cache.ready = true;
    return cache;
}

inline RadCtAbsorptionCache BuildRadCtAbsorptionCache(const BinningCorrectionConfig &cfg,
                                                      const std::string &absorptionFile) {
    RadCtAbsorptionCache cache;
    if (cfg.radBins.size() < 2 || cfg.ctBinsByRad.size() != cfg.radBins.size() - 1 || absorptionFile.empty()) {
        return cache;
    }

    auto chain = MakeChainFromFileForCorrection(absorptionFile, cfg.absorptionTree);
    ROOT::RDataFrame rdfBase(*chain);
    const std::string key = (cfg.isMatter == "matter") ? "matter"
                          : (cfg.isMatter == "antimatter") ? "antimatter"
                          : "both";
    auto calc = Absorption::RadCtDecayAbsorptionCalculator(&rdfBase, cfg.radBins, cfg.ctBinsByRad, cfg.originalCtaoAbsorption);
    calc.Calculate();
    const auto eff = calc.GetAbsorptionEfficiency(key);

    cache.radBins = cfg.radBins;
    cache.valuesByRad = eff.first;
    for (auto &row : cache.valuesByRad) {
        for (double &v : row) {
            if (v <= 0.0) v = 1.0;
        }
    }
    cache.ready = true;
    return cache;
}

}
