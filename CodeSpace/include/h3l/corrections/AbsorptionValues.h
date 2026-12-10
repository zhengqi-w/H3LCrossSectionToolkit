#pragma once

#include "h3l/corrections/AbsorptionCache.h"

namespace UnifiedAnalysis {

inline std::vector<BinValueWithError> ComputeAbsorptionPerBinWithErrors(const BinningCorrectionConfig &cfg,
                                                                        const std::vector<BinPlanItem> &items,
                                                                        const std::vector<double> &edges,
                                                                        const std::string &absorptionFileOverride = "",
                                                                        const PtCtAbsorptionCache *ptCtCache = nullptr,
                                                                        const RadCtAbsorptionCache *radCtCache = nullptr) {
    std::vector<BinValueWithError> out(items.size(), BinValueWithError{});
    if (edges.size() < 2 || items.empty()) return out;

    const std::string absoFile = absorptionFileOverride.empty() ? cfg.mcFileForAbsorption : absorptionFileOverride;
    if (absoFile.empty()) return out;

    if (cfg.mode == "pt_ct") {
        if (ptCtCache && ptCtCache->ready && ptCtCache->ptBins.size() >= 2) {
            const int ptIdx = FindPtIndex(ptCtCache->ptBins, items.front().ptMin, items.front().ptMax);
            if (ptIdx >= 0 && static_cast<size_t>(ptIdx) < ptCtCache->valuesByPt.size()) {
                const auto &vals = ptCtCache->valuesByPt[static_cast<size_t>(ptIdx)];
                for (size_t i = 0; i < items.size() && i < vals.size(); ++i) {
                    out[i].value = vals[i] > 0.0 ? vals[i] : 1.0;
                    out[i].error = 0.0;
                }
                return out;
            }
        }

        auto cache = BuildPtCtAbsorptionCache(cfg, absoFile);
        if (cache.ready) {
            const int ptIdx = FindPtIndex(cache.ptBins, items.front().ptMin, items.front().ptMax);
            if (ptIdx >= 0 && static_cast<size_t>(ptIdx) < cache.valuesByPt.size()) {
                const auto &vals = cache.valuesByPt[static_cast<size_t>(ptIdx)];
                for (size_t i = 0; i < items.size() && i < vals.size(); ++i) {
                    out[i].value = vals[i] > 0.0 ? vals[i] : 1.0;
                    out[i].error = 0.0;
                }
                return out;
            }
        }
        return out;
    }

    if (cfg.mode == "rad_ct") {
        if (radCtCache && radCtCache->ready && radCtCache->radBins.size() >= 2) {
            const int radIdx = FindPtIndex(radCtCache->radBins, items.front().radMin, items.front().radMax);
            if (radIdx >= 0 && static_cast<size_t>(radIdx) < radCtCache->valuesByRad.size()) {
                const auto &vals = radCtCache->valuesByRad[static_cast<size_t>(radIdx)];
                for (size_t i = 0; i < items.size() && i < vals.size(); ++i) {
                    out[i].value = vals[i] > 0.0 ? vals[i] : 1.0;
                    out[i].error = 0.0;
                }
                return out;
            }
        }

        auto cache = BuildRadCtAbsorptionCache(cfg, absoFile);
        if (cache.ready) {
            const int radIdx = FindPtIndex(cache.radBins, items.front().radMin, items.front().radMax);
            if (radIdx >= 0 && static_cast<size_t>(radIdx) < cache.valuesByRad.size()) {
                const auto &vals = cache.valuesByRad[static_cast<size_t>(radIdx)];
                for (size_t i = 0; i < items.size() && i < vals.size(); ++i) {
                    out[i].value = vals[i] > 0.0 ? vals[i] : 1.0;
                    out[i].error = 0.0;
                }
                return out;
            }
        }
        return out;
    }

    auto chain = MakeChainFromFileForCorrection(absoFile, cfg.absorptionTree);
    ROOT::RDataFrame rdf(*chain);
    ROOT::RDF::RNode node(rdf);

    if (cfg.mode == "bdt_spectrum" || cfg.mode == "topology_spectrum") {
        Absorption::SpectrumAbsorptionCalculator calc(node, edges, cfg.originalCtaoAbsorption);
        calc.Calculate();
        std::string key = cfg.isMatter;
        if (key != "both" && key != "matter" && key != "antimatter") key = "both";
        const auto &ratioMap = calc.Ratio();
        auto it = ratioMap.find(key);
        if (it != ratioMap.end()) {
            const TH1F &src = it->second;
            for (size_t i = 0; i < items.size(); ++i) {
                out[i].value = src.GetBinContent(static_cast<int>(i + 1));
                out[i].error = src.GetBinError(static_cast<int>(i + 1));
                if (out[i].value <= 0.0) out[i].value = 1.0;
            }
        }
        return out;
    }

    for (size_t i = 0; i < items.size(); ++i) {
        Absorption::CtAbsorptionCalculator calc(node, items[i].ctMin, items[i].ctMax, cfg.originalCtaoAbsorption);
        calc.Calculate();
        const auto &res = calc.Result();
        if (cfg.isMatter == "matter") {
            out[i].value = res.effMatter;
            out[i].error = res.errMatter;
        } else if (cfg.isMatter == "antimatter") {
            out[i].value = res.effAnti;
            out[i].error = res.errAnti;
        } else {
            out[i].value = res.effBoth;
            out[i].error = res.errBoth;
        }
        if (out[i].value <= 0.0) out[i].value = 1.0;
    }
    return out;
}

inline std::vector<double> ComputeAbsorptionPerBin(const BinningCorrectionConfig &cfg,
                                                   const std::vector<BinPlanItem> &items,
                                                   const std::vector<double> &edges,
                                                   const std::string &absorptionFileOverride = "",
                                                   const PtCtAbsorptionCache *ptCtCache = nullptr,
                                                   const RadCtAbsorptionCache *radCtCache = nullptr) {
    const auto withErr = ComputeAbsorptionPerBinWithErrors(cfg, items, edges, absorptionFileOverride, ptCtCache, radCtCache);
    std::vector<double> out;
    out.reserve(withErr.size());
    for (const auto &v : withErr) out.push_back(v.value);
    return out;
}

}
