#pragma once

#include "h3l/corrections/LifetimeAcceptanceCache.h"

namespace UnifiedAnalysis {

inline SpectrumAcceptanceCache BuildSpectrumAcceptanceCache(const BinningCorrectionConfig &cfg,
                                                            const std::string &mcFileForAcceptance) {
    SpectrumAcceptanceCache cache;
    if (!(cfg.mode == "bdt_spectrum" || cfg.mode == "topology_spectrum")) return cache;
    if (mcFileForAcceptance.empty()) return cache;
    if (cfg.cenBins.size() < 2) return cache;
    if (cfg.ptBinsByCentrality.size() != cfg.cenBins.size() - 1) return cache;

    auto mcChain = MakeChainFromFileForCorrection(mcFileForAcceptance, cfg.mcTree);
    ROOT::RDataFrame rdf(*mcChain);
    auto mcReady = GeneralHelper::CorrectAndConvertRDF(rdf, false, true, false);
    ROOT::RDF::RNode mcNode = ApplyCalibratedItsNsigmaForAcceptance(ROOT::RDF::RNode(mcReady), cfg);

    auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
        mcNode,
        std::vector<double>{},
        std::vector<double>{},
        std::vector<std::vector<double>>{},
        cfg.cenBins,
        cfg.ptBinsByCentrality,
        cfg.mcEfficiencySelection,
        std::vector<std::string>{},
        cfg.mode == "topology_spectrum" ? cfg.topologySelectionsByCentrality
                                        : std::vector<std::vector<std::string>>{},
        cfg.mcAcceptanceRequireTwoBody);

    const auto &hVec = (cfg.isMatter == "matter") ? accRes.acc_pt_per_cent_matter
                      : (cfg.isMatter == "antimatter") ? accRes.acc_pt_per_cent_antimatter
                      : accRes.acc_pt_per_cent;
    const auto &hGenVec = (cfg.isMatter == "matter") ? accRes.evsel_pt_per_cent_matter
                         : (cfg.isMatter == "antimatter") ? accRes.evsel_pt_per_cent_antimatter
                         : accRes.evsel_pt_per_cent;

    cache.cenBins = cfg.cenBins;
    cache.ptBinsByCentrality = cfg.ptBinsByCentrality;
    cache.valuesByCentrality.assign(cfg.ptBinsByCentrality.size(), std::vector<BinValueWithError>{});
    cache.genCountsByCentrality.assign(cfg.ptBinsByCentrality.size(), std::vector<double>{});

    for (size_t ic = 0; ic < cfg.ptBinsByCentrality.size(); ++ic) {
        const auto &ptEdges = cfg.ptBinsByCentrality[ic];
        if (ptEdges.size() < 2) continue;
        cache.valuesByCentrality[ic].assign(ptEdges.size() - 1, BinValueWithError{});
        cache.genCountsByCentrality[ic].assign(ptEdges.size() - 1, 0.0);
        if (ic < hVec.size() && hVec[ic]) {
            for (size_t ip = 0; ip + 1 < ptEdges.size(); ++ip) {
                const int bin = static_cast<int>(ip + 1);
                double v = hVec[ic]->GetBinContent(bin);
                double e = hVec[ic]->GetBinError(bin);
                if (v <= 0.0) v = 1.0;
                cache.valuesByCentrality[ic][ip] = BinValueWithError{v, e};
            }
        }
        if (ic < hGenVec.size() && hGenVec[ic]) {
            for (size_t ip = 0; ip + 1 < ptEdges.size(); ++ip) {
                cache.genCountsByCentrality[ic][ip] = hGenVec[ic]->GetBinContent(static_cast<int>(ip + 1));
            }
        }
    }

    if (cfg.useSpectrumMcCentralityOverrides) {
        for (size_t ic = 0; ic < cfg.ptBinsByCentrality.size() && ic + 1 < cfg.cenBins.size(); ++ic) {
            const auto *ov = FindSpectrumMcCentralityOverride(cfg, cfg.cenBins[ic], cfg.cenBins[ic + 1]);
            if (!ov) continue;

            const auto &ptEdges = cfg.ptBinsByCentrality[ic];
            if (ptEdges.size() < 2) continue;

            std::vector<std::vector<std::string>> topoForTarget;
            if (cfg.mode == "topology_spectrum") {
                topoForTarget.resize(1);
                if (ic < cfg.topologySelectionsByCentrality.size()) {
                    topoForTarget.front() = cfg.topologySelectionsByCentrality[ic];
                }
                if (topoForTarget.front().size() != ptEdges.size() - 1) {
                    topoForTarget.front().assign(ptEdges.size() - 1, std::string{});
                }
            }

            auto overrideAcc = AcceptanceHelper::ComputeAcceptanceFlexible(
                mcNode,
                std::vector<double>{},
                std::vector<double>{},
                std::vector<std::vector<double>>{},
                std::vector<double>{ov->sourceMin, ov->sourceMax},
                std::vector<std::vector<double>>{ptEdges},
                cfg.mcEfficiencySelection,
                std::vector<std::string>{},
                cfg.mode == "topology_spectrum" ? topoForTarget
                                                : std::vector<std::vector<std::string>>{},
                cfg.mcAcceptanceRequireTwoBody);

            TH1D *src = (cfg.isMatter == "matter")
                            ? (!overrideAcc.acc_pt_per_cent_matter.empty() ? overrideAcc.acc_pt_per_cent_matter.front() : nullptr)
                        : (cfg.isMatter == "antimatter")
                            ? (!overrideAcc.acc_pt_per_cent_antimatter.empty() ? overrideAcc.acc_pt_per_cent_antimatter.front() : nullptr)
                            : (!overrideAcc.acc_pt_per_cent.empty() ? overrideAcc.acc_pt_per_cent.front() : nullptr);
            TH1D *srcGen = (cfg.isMatter == "matter")
                               ? (!overrideAcc.evsel_pt_per_cent_matter.empty() ? overrideAcc.evsel_pt_per_cent_matter.front() : nullptr)
                           : (cfg.isMatter == "antimatter")
                               ? (!overrideAcc.evsel_pt_per_cent_antimatter.empty() ? overrideAcc.evsel_pt_per_cent_antimatter.front() : nullptr)
                               : (!overrideAcc.evsel_pt_per_cent.empty() ? overrideAcc.evsel_pt_per_cent.front() : nullptr);
            if (src) {
                cache.valuesByCentrality[ic].assign(ptEdges.size() - 1, BinValueWithError{});
                cache.genCountsByCentrality[ic].assign(ptEdges.size() - 1, 0.0);
                for (size_t ip = 0; ip + 1 < ptEdges.size(); ++ip) {
                    const int bin = static_cast<int>(ip + 1);
                    double v = src->GetBinContent(bin);
                    double e = src->GetBinError(bin);
                    if (v <= 0.0) v = 1.0;
                    cache.valuesByCentrality[ic][ip] = BinValueWithError{v, e};
                    if (srcGen) {
                        cache.genCountsByCentrality[ic][ip] = srcGen->GetBinContent(bin);
                    }
                }
                Info("BinningCorrectionHelper",
                     "Spectrum MC acceptance for target %.0f-%.0f%% uses MC centrality %.0f-%.0f%%",
                     cfg.cenBins[ic], cfg.cenBins[ic + 1], ov->sourceMin, ov->sourceMax);
            }
            overrideAcc.Clear();
        }
    }

    cache.ready = true;
    accRes.Clear();
    return cache;
}

inline SpectrumAcceptanceCache BuildWeightedSpectrumAcceptanceCache(const BinningCorrectionConfig &cfg) {
    SpectrumAcceptanceCache out;
    if (cfg.mcFilesForAcceptance.empty()) return out;

    std::vector<SpectrumAcceptanceCache> periodCaches;
    periodCaches.reserve(cfg.mcFilesForAcceptance.size());
    bool initialized = false;
    for (size_t imc = 0; imc < cfg.mcFilesForAcceptance.size(); ++imc) {
        const auto periodCfg = ConfigForAcceptanceFile(cfg, imc);
        auto one = BuildSpectrumAcceptanceCache(periodCfg, cfg.mcFilesForAcceptance[imc]);
        if (!one.ready) continue;
        if (!initialized) {
            out.cenBins = one.cenBins;
            out.ptBinsByCentrality = one.ptBinsByCentrality;
            out.valuesByCentrality.assign(one.valuesByCentrality.size(), std::vector<BinValueWithError>{});
            out.genCountsByCentrality.assign(one.valuesByCentrality.size(), std::vector<double>{});
            for (size_t ic = 0; ic < one.valuesByCentrality.size(); ++ic) {
                out.valuesByCentrality[ic].assign(one.valuesByCentrality[ic].size(), BinValueWithError{0.0, 0.0});
                out.genCountsByCentrality[ic].assign(one.valuesByCentrality[ic].size(), 0.0);
            }
            initialized = true;
        }
        periodCaches.push_back(std::move(one));
    }
    if (!initialized) return out;

    for (size_t ic = 0; ic < out.valuesByCentrality.size(); ++ic) {
        for (size_t ip = 0; ip < out.valuesByCentrality[ic].size(); ++ip) {
            std::vector<double> counts(periodCaches.size(), 0.0);
            for (size_t imc = 0; imc < periodCaches.size(); ++imc) {
                if (ic < periodCaches[imc].genCountsByCentrality.size() &&
                    ip < periodCaches[imc].genCountsByCentrality[ic].size()) {
                    counts[imc] = periodCaches[imc].genCountsByCentrality[ic][ip];
                }
            }
            const auto weights = NormalizedSingleBinCountWeights(counts, periodCaches.size());
            for (size_t imc = 0; imc < periodCaches.size(); ++imc) {
                if (ic >= periodCaches[imc].valuesByCentrality.size() ||
                    ip >= periodCaches[imc].valuesByCentrality[ic].size()) {
                    continue;
                }
                const double v = periodCaches[imc].valuesByCentrality[ic][ip].value > 0.0
                                     ? periodCaches[imc].valuesByCentrality[ic][ip].value
                                     : 1.0;
                const double e = periodCaches[imc].valuesByCentrality[ic][ip].error;
                out.valuesByCentrality[ic][ip].value += weights[imc] * v;
                out.valuesByCentrality[ic][ip].error =
                    std::hypot(out.valuesByCentrality[ic][ip].error, weights[imc] * e);
                out.genCountsByCentrality[ic][ip] += counts[imc];
            }
            if (out.valuesByCentrality[ic][ip].value <= 0.0) {
                out.valuesByCentrality[ic][ip].value = 1.0;
            }
        }
    }
    out.ready = true;
    return out;
}

}
