#pragma once

#include "h3l/corrections/CorrectionInputs.h"

namespace UnifiedAnalysis {

inline PtCtAcceptanceCache BuildPtCtAcceptanceCache(const BinningCorrectionConfig &cfg,
                                                    const std::string &mcFileForAcceptance) {
    PtCtAcceptanceCache cache;
    if (cfg.ptBins.size() < 2 || cfg.ctBinsByPt.size() != cfg.ptBins.size() - 1 || mcFileForAcceptance.empty()) {
        return cache;
    }

    auto mcChain = MakeChainFromFileForCorrection(mcFileForAcceptance, cfg.mcTree);
    ROOT::RDataFrame rdf(*mcChain);
    auto mcReady = GeneralHelper::CorrectAndConvertRDF(rdf, false, true, false);
    ROOT::RDF::RNode mcNode = ApplyCalibratedItsNsigmaForAcceptance(ROOT::RDF::RNode(mcReady), cfg);

    auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
        mcNode,
        cfg.ptBins,
        std::vector<double>{},
        cfg.ctBinsByPt,
        std::vector<double>{},
        std::vector<std::vector<double>>{},
        cfg.mcEfficiencySelection,
        std::vector<std::string>{},
        std::vector<std::vector<std::string>>{},
        cfg.mcAcceptanceRequireTwoBody);

    const auto &hVec = (cfg.isMatter == "matter") ? accRes.acc_ct_per_pt_matter
                      : (cfg.isMatter == "antimatter") ? accRes.acc_ct_per_pt_antimatter
                      : accRes.acc_ct_per_pt;
    const auto &hGenVec = (cfg.isMatter == "matter") ? accRes.evsel_ct_per_pt_matter
                         : (cfg.isMatter == "antimatter") ? accRes.evsel_ct_per_pt_antimatter
                         : accRes.evsel_ct_per_pt;

    cache.ptBins = cfg.ptBins;
    cache.valuesByPt.assign(cfg.ctBinsByPt.size(), std::vector<double>{});
    cache.genCountsByPt.assign(cfg.ctBinsByPt.size(), std::vector<double>{});
    cache.errorsByPt.assign(cfg.ctBinsByPt.size(), std::vector<double>{});
    for (size_t ipt = 0; ipt < cfg.ctBinsByPt.size(); ++ipt) {
        const auto &ctEdges = cfg.ctBinsByPt[ipt];
        if (ctEdges.size() < 2) continue;
        cache.valuesByPt[ipt].assign(ctEdges.size() - 1, 1.0);
        cache.genCountsByPt[ipt].assign(ctEdges.size() - 1, 0.0);
        cache.errorsByPt[ipt].assign(ctEdges.size() - 1, 0.0);
        if (ipt < hVec.size() && hVec[ipt]) {
            for (size_t ict = 0; ict + 1 < ctEdges.size(); ++ict) {
                double v = hVec[ipt]->GetBinContent(static_cast<int>(ict + 1));
                if (v <= 0.0) v = 1.0;
                cache.valuesByPt[ipt][ict] = v;
                cache.errorsByPt[ipt][ict] = hVec[ipt]->GetBinError(static_cast<int>(ict + 1));
            }
        }
        if (ipt < hGenVec.size() && hGenVec[ipt]) {
            for (size_t ict = 0; ict + 1 < ctEdges.size(); ++ict) {
                cache.genCountsByPt[ipt][ict] = hGenVec[ipt]->GetBinContent(static_cast<int>(ict + 1));
            }
        }
    }
    cache.ready = true;
    accRes.Clear();
    return cache;
}

inline std::vector<double> NormalizedWeights(std::vector<double> weights, size_t n) {
    if (n == 0) return {};
    if (weights.size() != n) weights.assign(n, 1.0);
    double sum = 0.0;
    for (double &w : weights) {
        if (!std::isfinite(w) || w < 0.0) w = 0.0;
        sum += w;
    }
    if (sum <= 0.0) {
        weights.assign(n, 1.0 / static_cast<double>(n));
        return weights;
    }
    for (double &w : weights) w /= sum;
    return weights;
}

inline std::vector<double> NormalizedSingleBinCountWeights(const std::vector<double> &counts, size_t n) {
    std::vector<double> weights(n, 0.0);
    double sum = 0.0;
    for (size_t i = 0; i < n && i < counts.size(); ++i) {
        const double c = counts[i];
        if (std::isfinite(c) && c > 0.0) {
            weights[i] = c;
            sum += c;
        }
    }
    if (sum <= 0.0) {
        weights.assign(n, n > 0 ? 1.0 / static_cast<double>(n) : 0.0);
        return weights;
    }
    for (double &w : weights) w /= sum;
    return weights;
}

inline PtCtAcceptanceCache BuildWeightedPtCtAcceptanceCache(const BinningCorrectionConfig &cfg) {
    PtCtAcceptanceCache out;
    if (cfg.mcFilesForAcceptance.empty()) return out;

    std::vector<PtCtAcceptanceCache> periodCaches;
    periodCaches.reserve(cfg.mcFilesForAcceptance.size());
    bool initialized = false;
    for (size_t imc = 0; imc < cfg.mcFilesForAcceptance.size(); ++imc) {
        const auto periodCfg = ConfigForAcceptanceFile(cfg, imc);
        auto one = BuildPtCtAcceptanceCache(periodCfg, cfg.mcFilesForAcceptance[imc]);
        if (!one.ready) continue;
        if (!initialized) {
            out.ptBins = one.ptBins;
            out.valuesByPt.assign(one.valuesByPt.size(), std::vector<double>{});
            out.genCountsByPt.assign(one.valuesByPt.size(), std::vector<double>{});
            out.errorsByPt.assign(one.valuesByPt.size(), std::vector<double>{});
            for (size_t ip = 0; ip < one.valuesByPt.size(); ++ip) {
                out.valuesByPt[ip].assign(one.valuesByPt[ip].size(), 0.0);
                out.genCountsByPt[ip].assign(one.valuesByPt[ip].size(), 0.0);
                out.errorsByPt[ip].assign(one.valuesByPt[ip].size(), 0.0);
            }
            initialized = true;
        }
        periodCaches.push_back(std::move(one));
    }
    if (!initialized) return out;

    for (size_t ip = 0; ip < out.valuesByPt.size(); ++ip) {
        for (size_t ib = 0; ib < out.valuesByPt[ip].size(); ++ib) {
            std::vector<double> counts(periodCaches.size(), 0.0);
            for (size_t imc = 0; imc < periodCaches.size(); ++imc) {
                if (ip < periodCaches[imc].genCountsByPt.size() &&
                    ib < periodCaches[imc].genCountsByPt[ip].size()) {
                    counts[imc] = periodCaches[imc].genCountsByPt[ip][ib];
                }
            }
            const auto weights = NormalizedSingleBinCountWeights(counts, periodCaches.size());
            for (size_t imc = 0; imc < periodCaches.size(); ++imc) {
                if (ip >= periodCaches[imc].valuesByPt.size() ||
                    ib >= periodCaches[imc].valuesByPt[ip].size()) {
                    continue;
                }
                const double v = periodCaches[imc].valuesByPt[ip][ib] > 0.0 ? periodCaches[imc].valuesByPt[ip][ib] : 1.0;
                out.valuesByPt[ip][ib] += weights[imc] * v;
                out.errorsByPt[ip][ib] = std::hypot(out.errorsByPt[ip][ib],
                                                    weights[imc] * periodCaches[imc].errorsByPt[ip][ib]);
                out.genCountsByPt[ip][ib] += counts[imc];
            }
            if (out.valuesByPt[ip][ib] <= 0.0) out.valuesByPt[ip][ib] = 1.0;
        }
    }
    out.ready = true;
    return out;
}

inline RadCtAcceptanceCache BuildRadCtAcceptanceCache(const BinningCorrectionConfig &cfg,
                                                      const std::string &mcFileForAcceptance) {
    RadCtAcceptanceCache cache;
    if (cfg.radBins.size() < 2 || cfg.ctBinsByRad.size() != cfg.radBins.size() - 1 || mcFileForAcceptance.empty()) {
        return cache;
    }

    auto mcChain = MakeChainFromFileForCorrection(mcFileForAcceptance, cfg.mcTree);
    ROOT::RDataFrame rdf(*mcChain);
    auto mcReady = GeneralHelper::CorrectAndConvertRDF(rdf, false, true, false);
    ROOT::RDF::RNode mcNode = ApplyCalibratedItsNsigmaForAcceptance(ROOT::RDF::RNode(mcReady), cfg);

    auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
        mcNode,
        cfg.radBins,
        std::vector<double>{},
        cfg.ctBinsByRad,
        std::vector<double>{},
        std::vector<std::vector<double>>{},
        cfg.mcEfficiencySelection,
        std::vector<std::string>{},
        std::vector<std::vector<std::string>>{},
        cfg.mcAcceptanceRequireTwoBody,
        "fCentralityFT0C",
        "fIsSurvEvSel",
        "fIsReco",
        "fGenDecRad",
        "fGenCt",
        "fGenPt",
        cfg.mcAcceptanceConstrainDenominatorOuterBin);

    const auto &hVec = (cfg.isMatter == "matter") ? accRes.acc_ct_per_pt_matter
                      : (cfg.isMatter == "antimatter") ? accRes.acc_ct_per_pt_antimatter
                      : accRes.acc_ct_per_pt;
    const auto &hGenVec = (cfg.isMatter == "matter") ? accRes.evsel_ct_per_pt_matter
                         : (cfg.isMatter == "antimatter") ? accRes.evsel_ct_per_pt_antimatter
                         : accRes.evsel_ct_per_pt;

    cache.radBins = cfg.radBins;
    cache.valuesByRad.assign(cfg.ctBinsByRad.size(), std::vector<double>{});
    cache.genCountsByRad.assign(cfg.ctBinsByRad.size(), std::vector<double>{});
    cache.errorsByRad.assign(cfg.ctBinsByRad.size(), std::vector<double>{});
    for (size_t ir = 0; ir < cfg.ctBinsByRad.size(); ++ir) {
        const auto &ctEdges = cfg.ctBinsByRad[ir];
        if (ctEdges.size() < 2) continue;
        cache.valuesByRad[ir].assign(ctEdges.size() - 1, 1.0);
        cache.genCountsByRad[ir].assign(ctEdges.size() - 1, 0.0);
        cache.errorsByRad[ir].assign(ctEdges.size() - 1, 0.0);
        if (ir < hVec.size() && hVec[ir]) {
            for (size_t ict = 0; ict + 1 < ctEdges.size(); ++ict) {
                double v = hVec[ir]->GetBinContent(static_cast<int>(ict + 1));
                if (v <= 0.0) v = 1.0;
                cache.valuesByRad[ir][ict] = v;
                cache.errorsByRad[ir][ict] = hVec[ir]->GetBinError(static_cast<int>(ict + 1));
            }
        }
        if (ir < hGenVec.size() && hGenVec[ir]) {
            for (size_t ict = 0; ict + 1 < ctEdges.size(); ++ict) {
                cache.genCountsByRad[ir][ict] = hGenVec[ir]->GetBinContent(static_cast<int>(ict + 1));
            }
        }
    }
    cache.ready = true;
    accRes.Clear();
    return cache;
}

inline RadCtAcceptanceCache BuildWeightedRadCtAcceptanceCache(const BinningCorrectionConfig &cfg) {
    RadCtAcceptanceCache out;
    if (cfg.mcFilesForAcceptance.empty()) return out;

    std::vector<RadCtAcceptanceCache> periodCaches;
    periodCaches.reserve(cfg.mcFilesForAcceptance.size());
    bool initialized = false;
    for (size_t imc = 0; imc < cfg.mcFilesForAcceptance.size(); ++imc) {
        const auto periodCfg = ConfigForAcceptanceFile(cfg, imc);
        auto one = BuildRadCtAcceptanceCache(periodCfg, cfg.mcFilesForAcceptance[imc]);
        if (!one.ready) continue;
        if (!initialized) {
            out.radBins = one.radBins;
            out.valuesByRad.assign(one.valuesByRad.size(), std::vector<double>{});
            out.genCountsByRad.assign(one.valuesByRad.size(), std::vector<double>{});
            out.errorsByRad.assign(one.valuesByRad.size(), std::vector<double>{});
            for (size_t ir = 0; ir < one.valuesByRad.size(); ++ir) {
                out.valuesByRad[ir].assign(one.valuesByRad[ir].size(), 0.0);
                out.genCountsByRad[ir].assign(one.valuesByRad[ir].size(), 0.0);
                out.errorsByRad[ir].assign(one.valuesByRad[ir].size(), 0.0);
            }
            initialized = true;
        }
        periodCaches.push_back(std::move(one));
    }
    if (!initialized) return out;

    for (size_t ir = 0; ir < out.valuesByRad.size(); ++ir) {
        for (size_t ib = 0; ib < out.valuesByRad[ir].size(); ++ib) {
            std::vector<double> counts(periodCaches.size(), 0.0);
            for (size_t imc = 0; imc < periodCaches.size(); ++imc) {
                if (ir < periodCaches[imc].genCountsByRad.size() &&
                    ib < periodCaches[imc].genCountsByRad[ir].size()) {
                    counts[imc] = periodCaches[imc].genCountsByRad[ir][ib];
                }
            }
            const auto weights = NormalizedSingleBinCountWeights(counts, periodCaches.size());
            for (size_t imc = 0; imc < periodCaches.size(); ++imc) {
                if (ir >= periodCaches[imc].valuesByRad.size() ||
                    ib >= periodCaches[imc].valuesByRad[ir].size()) {
                    continue;
                }
                const double v = periodCaches[imc].valuesByRad[ir][ib] > 0.0 ? periodCaches[imc].valuesByRad[ir][ib] : 1.0;
                out.valuesByRad[ir][ib] += weights[imc] * v;
                out.errorsByRad[ir][ib] = std::hypot(out.errorsByRad[ir][ib],
                                                     weights[imc] * periodCaches[imc].errorsByRad[ir][ib]);
                out.genCountsByRad[ir][ib] += counts[imc];
            }
            if (out.valuesByRad[ir][ib] <= 0.0) out.valuesByRad[ir][ib] = 1.0;
        }
    }
    out.ready = true;
    return out;
}

}
