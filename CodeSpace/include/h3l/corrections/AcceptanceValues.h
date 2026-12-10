#pragma once

#include "h3l/corrections/SpectrumAcceptanceCache.h"

namespace UnifiedAnalysis {

inline std::vector<double> ComputeGeneratedCountsPerBinForAcceptance(const BinningCorrectionConfig &cfg,
                                                                     const std::vector<BinPlanItem> &items,
                                                                     const std::vector<double> &edges,
                                                                     const std::string &mcFileForAcceptance) {
    std::vector<double> out(items.size(), 0.0);
    if (edges.size() < 2 || items.empty() || mcFileForAcceptance.empty()) return out;

    auto mcChain = MakeChainFromFileForCorrection(mcFileForAcceptance, cfg.mcTree);
    ROOT::RDataFrame rdf(*mcChain);
    auto mcReady = GeneralHelper::CorrectAndConvertRDF(rdf, false, true, false);
    ROOT::RDF::RNode mcNode = ApplyCalibratedItsNsigmaForAcceptance(ROOT::RDF::RNode(mcReady), cfg);

    auto fillFromHist = [&](TH1D *src) {
        if (!src) return;
        for (size_t i = 0; i < items.size(); ++i) {
            out[i] = src->GetBinContent(static_cast<int>(i + 1));
        }
    };

    if (cfg.mode == "bdt_spectrum") {
        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{edges},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            cfg.mcEfficiencySelection,
            std::vector<std::string>{},
            std::vector<std::vector<std::string>>{},
            cfg.mcAcceptanceRequireTwoBody);
        TH1D *src = (cfg.isMatter == "matter") ? accRes.evsel_pt_matter
                  : (cfg.isMatter == "antimatter") ? accRes.evsel_pt_antimatter
                  : accRes.evsel_pt_both;
        fillFromHist(src);
        accRes.Clear();
        return out;
    }

    if (cfg.mode == "topology_spectrum") {
        std::vector<std::string> topoSel;
        topoSel.reserve(items.size());
        for (const auto &item : items) topoSel.push_back(item.topologySelection);

        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            std::vector<double>{items.front().cenMin, items.front().cenMax},
            std::vector<std::vector<double>>{edges},
            cfg.mcEfficiencySelection,
            std::vector<std::string>{},
            std::vector<std::vector<std::string>>{topoSel},
            cfg.mcAcceptanceRequireTwoBody);
        TH1D *src = (cfg.isMatter == "matter")
                        ? (!accRes.evsel_pt_per_cent_matter.empty() ? accRes.evsel_pt_per_cent_matter.front() : nullptr)
                    : (cfg.isMatter == "antimatter")
                        ? (!accRes.evsel_pt_per_cent_antimatter.empty() ? accRes.evsel_pt_per_cent_antimatter.front() : nullptr)
                        : (!accRes.evsel_pt_per_cent.empty() ? accRes.evsel_pt_per_cent.front() : nullptr);
        fillFromHist(src);
        accRes.Clear();
        return out;
    }

    if (cfg.mode == "pt_ct") {
        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{items.front().ptMin, items.front().ptMax},
            std::vector<double>{},
            std::vector<std::vector<double>>{edges},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            cfg.mcEfficiencySelection,
            std::vector<std::string>{},
            std::vector<std::vector<std::string>>{},
            cfg.mcAcceptanceRequireTwoBody,
            "fCentralityFT0C",
            "fIsSurvEvSel",
            "fIsReco",
            "fAbsGenPt",
            "fGenCt",
            "fGenPt",
            cfg.mcAcceptanceConstrainDenominatorOuterBin);
        TH1D *src = (cfg.isMatter == "matter")
                        ? (!accRes.evsel_ct_per_pt_matter.empty() ? accRes.evsel_ct_per_pt_matter.front() : nullptr)
                    : (cfg.isMatter == "antimatter")
                        ? (!accRes.evsel_ct_per_pt_antimatter.empty() ? accRes.evsel_ct_per_pt_antimatter.front() : nullptr)
                        : (!accRes.evsel_ct_per_pt.empty() ? accRes.evsel_ct_per_pt.front() : nullptr);
        fillFromHist(src);
        accRes.Clear();
        return out;
    }

    if (cfg.mode == "rad_ct") {
        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{items.front().radMin, items.front().radMax},
            std::vector<double>{},
            std::vector<std::vector<double>>{edges},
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
        TH1D *src = (cfg.isMatter == "matter")
                        ? (!accRes.evsel_ct_per_pt_matter.empty() ? accRes.evsel_ct_per_pt_matter.front() : nullptr)
                    : (cfg.isMatter == "antimatter")
                        ? (!accRes.evsel_ct_per_pt_antimatter.empty() ? accRes.evsel_ct_per_pt_antimatter.front() : nullptr)
                        : (!accRes.evsel_ct_per_pt.empty() ? accRes.evsel_ct_per_pt.front() : nullptr);
        fillFromHist(src);
        accRes.Clear();
        return out;
    }

    auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
        mcNode,
        std::vector<double>{},
        std::vector<double>{edges},
        std::vector<std::vector<double>>{},
        std::vector<double>{},
        std::vector<std::vector<double>>{},
        cfg.mcEfficiencySelection,
        std::vector<std::string>{},
        std::vector<std::vector<std::string>>{},
        cfg.mcAcceptanceRequireTwoBody);
    TH1D *src = (cfg.isMatter == "matter") ? accRes.evsel_ct_matter
              : (cfg.isMatter == "antimatter") ? accRes.evsel_ct_antimatter
              : accRes.evsel_ct_both;
    fillFromHist(src);
    accRes.Clear();
    return out;
}

inline std::vector<BinValueWithError> ComputeAcceptancePerBinWithErrors(const BinningCorrectionConfig &cfg,
                                                                        const std::vector<BinPlanItem> &items,
                                                                        const std::vector<double> &edges,
                                                                        const std::string &mcFileForAcceptance,
                                                                        const PtCtAcceptanceCache *ptCtCache = nullptr,
                                                                        const RadCtAcceptanceCache *radCtCache = nullptr,
                                                                        const SpectrumAcceptanceCache *spectrumCache = nullptr) {
    std::vector<BinValueWithError> out(items.size(), BinValueWithError{});
    if (edges.size() < 2 || items.empty()) return out;

    if (cfg.mode == "pt_ct" && ptCtCache && ptCtCache->ready && ptCtCache->ptBins.size() >= 2) {
        const int ptIdx = FindPtIndex(ptCtCache->ptBins, items.front().ptMin, items.front().ptMax);
        const bool matchingCtEdges =
            ptIdx >= 0 &&
            static_cast<size_t>(ptIdx) < cfg.ctBinsByPt.size() &&
            SameBinEdges(cfg.ctBinsByPt[static_cast<size_t>(ptIdx)], edges);
        if (matchingCtEdges && static_cast<size_t>(ptIdx) < ptCtCache->valuesByPt.size()) {
            const auto &vals = ptCtCache->valuesByPt[static_cast<size_t>(ptIdx)];
            if (vals.size() == items.size()) {
                for (size_t i = 0; i < items.size(); ++i) {
                    out[i].value = vals[i] > 0.0 ? vals[i] : 1.0;
                    out[i].error = (static_cast<size_t>(ptIdx) < ptCtCache->errorsByPt.size() &&
                                    i < ptCtCache->errorsByPt[ptIdx].size())
                                       ? ptCtCache->errorsByPt[ptIdx][i] : 0.0;
                }
                return out;
            }
        }
    }

    if (cfg.mode == "rad_ct" && radCtCache && radCtCache->ready && radCtCache->radBins.size() >= 2) {
        const int radIdx = FindPtIndex(radCtCache->radBins, items.front().radMin, items.front().radMax);
        const bool matchingCtEdges =
            radIdx >= 0 &&
            static_cast<size_t>(radIdx) < cfg.ctBinsByRad.size() &&
            SameBinEdges(cfg.ctBinsByRad[static_cast<size_t>(radIdx)], edges);
        if (matchingCtEdges && static_cast<size_t>(radIdx) < radCtCache->valuesByRad.size()) {
            const auto &vals = radCtCache->valuesByRad[static_cast<size_t>(radIdx)];
            if (vals.size() == items.size()) {
                for (size_t i = 0; i < items.size(); ++i) {
                    out[i].value = vals[i] > 0.0 ? vals[i] : 1.0;
                    out[i].error = (static_cast<size_t>(radIdx) < radCtCache->errorsByRad.size() &&
                                    i < radCtCache->errorsByRad[radIdx].size())
                                       ? radCtCache->errorsByRad[radIdx][i] : 0.0;
                }
                return out;
            }
        }
    }

    if ((cfg.mode == "bdt_spectrum" || cfg.mode == "topology_spectrum") &&
        spectrumCache && spectrumCache->ready && !items.empty()) {
        const int cenIdx = FindCentralityIndex(spectrumCache->cenBins, items.front().cenMin, items.front().cenMax);
        if (cenIdx >= 0 && static_cast<size_t>(cenIdx) < spectrumCache->ptBinsByCentrality.size() &&
            static_cast<size_t>(cenIdx) < spectrumCache->valuesByCentrality.size()) {
            const auto &ptEdges = spectrumCache->ptBinsByCentrality[static_cast<size_t>(cenIdx)];
            const auto &vals = spectrumCache->valuesByCentrality[static_cast<size_t>(cenIdx)];
            for (size_t i = 0; i < items.size(); ++i) {
                const int ptIdx = FindPtIndex(ptEdges, items[i].ptMin, items[i].ptMax);
                if (ptIdx >= 0 && static_cast<size_t>(ptIdx) < vals.size()) {
                    out[i] = vals[static_cast<size_t>(ptIdx)];
                    if (out[i].value <= 0.0) out[i].value = 1.0;
                }
            }
            return out;
        }
    }

    if (cfg.mcFilesForAcceptance.size() > 1) {
        for (auto &v : out) v = BinValueWithError{0.0, 0.0};
        BinningCorrectionConfig singleCfg = cfg;
        singleCfg.mcFilesForAcceptance.clear();
        singleCfg.mcFileWeights.clear();
        singleCfg.mcFileWeightsByCentrality.clear();
        std::vector<std::vector<BinValueWithError>> valuesByPeriod;
        std::vector<std::vector<double>> genCountsByPeriod;
        valuesByPeriod.reserve(cfg.mcFilesForAcceptance.size());
        genCountsByPeriod.reserve(cfg.mcFilesForAcceptance.size());
        for (size_t imc = 0; imc < cfg.mcFilesForAcceptance.size(); ++imc) {
            valuesByPeriod.push_back(ComputeAcceptancePerBinWithErrors(singleCfg,
                                                                       items,
                                                                       edges,
                                                                       cfg.mcFilesForAcceptance[imc],
                                                                       nullptr,
                                                                       nullptr,
                                                                       nullptr));
            genCountsByPeriod.push_back(ComputeGeneratedCountsPerBinForAcceptance(singleCfg,
                                                                                  items,
                                                                                  edges,
                                                                                  cfg.mcFilesForAcceptance[imc]));
        }
        for (size_t ib = 0; ib < out.size(); ++ib) {
            std::vector<double> counts(valuesByPeriod.size(), 0.0);
            for (size_t imc = 0; imc < genCountsByPeriod.size(); ++imc) {
                if (ib < genCountsByPeriod[imc].size()) counts[imc] = genCountsByPeriod[imc][ib];
            }
            const auto weights = NormalizedSingleBinCountWeights(counts, valuesByPeriod.size());
            for (size_t imc = 0; imc < valuesByPeriod.size(); ++imc) {
                if (ib >= valuesByPeriod[imc].size()) continue;
                const double v = valuesByPeriod[imc][ib].value > 0.0 ? valuesByPeriod[imc][ib].value : 1.0;
                out[ib].value += weights[imc] * v;
                out[ib].error = std::hypot(out[ib].error, weights[imc] * valuesByPeriod[imc][ib].error);
            }
        }
        for (auto &v : out) {
            if (v.value <= 0.0) v.value = 1.0;
        }
        return out;
    }

    if (mcFileForAcceptance.empty()) return out;

    auto mcChain = MakeChainFromFileForCorrection(mcFileForAcceptance, cfg.mcTree);
    ROOT::RDataFrame rdf(*mcChain);
    auto mcReady = GeneralHelper::CorrectAndConvertRDF(rdf, false, true, false);
    ROOT::RDF::RNode mcNode = ApplyCalibratedItsNsigmaForAcceptance(ROOT::RDF::RNode(mcReady), cfg);

    if (cfg.mode == "bdt_spectrum") {
        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{edges},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            cfg.mcEfficiencySelection,
            std::vector<std::string>{},
            std::vector<std::vector<std::string>>{},
            cfg.mcAcceptanceRequireTwoBody);
        TH1D *src = (cfg.isMatter == "matter") ? accRes.acc_pt_matter
                  : (cfg.isMatter == "antimatter") ? accRes.acc_pt_antimatter
                  : accRes.acc_pt_both;
        if (src) {
            for (size_t i = 0; i < items.size(); ++i) {
                out[i].value = src->GetBinContent(static_cast<int>(i + 1));
                out[i].error = src->GetBinError(static_cast<int>(i + 1));
                if (out[i].value <= 0.0) out[i].value = 1.0;
            }
        }
        accRes.Clear();
        return out;
    }

    if (cfg.mode == "topology_spectrum") {
        std::vector<std::string> topoSel;
        topoSel.reserve(items.size());
        for (const auto &item : items) topoSel.push_back(item.topologySelection);

        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            std::vector<double>{items.front().cenMin, items.front().cenMax},
            std::vector<std::vector<double>>{edges},
            cfg.mcEfficiencySelection,
            std::vector<std::string>{},
            std::vector<std::vector<std::string>>{topoSel},
            cfg.mcAcceptanceRequireTwoBody);
        TH1D *src = (cfg.isMatter == "matter")
                        ? (!accRes.acc_pt_per_cent_matter.empty() ? accRes.acc_pt_per_cent_matter.front() : nullptr)
                    : (cfg.isMatter == "antimatter")
                        ? (!accRes.acc_pt_per_cent_antimatter.empty() ? accRes.acc_pt_per_cent_antimatter.front() : nullptr)
                        : (!accRes.acc_pt_per_cent.empty() ? accRes.acc_pt_per_cent.front() : nullptr);
        if (src) {
            for (size_t i = 0; i < items.size(); ++i) {
                out[i].value = src->GetBinContent(static_cast<int>(i + 1));
                out[i].error = src->GetBinError(static_cast<int>(i + 1));
                if (out[i].value <= 0.0) out[i].value = 1.0;
            }
        }
        accRes.Clear();
        return out;
    }

    if (cfg.mode == "pt_ct") {
        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{items.front().ptMin, items.front().ptMax},
            std::vector<double>{},
            std::vector<std::vector<double>>{edges},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            cfg.mcEfficiencySelection,
            std::vector<std::string>{},
            std::vector<std::vector<std::string>>{},
            cfg.mcAcceptanceRequireTwoBody,
            "fCentralityFT0C",
            "fIsSurvEvSel",
            "fIsReco",
            "fAbsGenPt",
            "fGenCt",
            "fGenPt",
            cfg.mcAcceptanceConstrainDenominatorOuterBin);
        TH1D *src = (cfg.isMatter == "matter")
                        ? (!accRes.acc_ct_per_pt_matter.empty() ? accRes.acc_ct_per_pt_matter.front() : nullptr)
                    : (cfg.isMatter == "antimatter")
                        ? (!accRes.acc_ct_per_pt_antimatter.empty() ? accRes.acc_ct_per_pt_antimatter.front() : nullptr)
                        : (!accRes.acc_ct_per_pt.empty() ? accRes.acc_ct_per_pt.front() : nullptr);
        if (src) {
            for (size_t i = 0; i < items.size(); ++i) {
                out[i].value = src->GetBinContent(static_cast<int>(i + 1));
                out[i].error = src->GetBinError(static_cast<int>(i + 1));
                if (out[i].value <= 0.0) out[i].value = 1.0;
            }
        }
        accRes.Clear();
        return out;
    }

    if (cfg.mode == "rad_ct") {
        auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
            mcNode,
            std::vector<double>{items.front().radMin, items.front().radMax},
            std::vector<double>{},
            std::vector<std::vector<double>>{edges},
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
        TH1D *src = (cfg.isMatter == "matter")
                        ? (!accRes.acc_ct_per_pt_matter.empty() ? accRes.acc_ct_per_pt_matter.front() : nullptr)
                    : (cfg.isMatter == "antimatter")
                        ? (!accRes.acc_ct_per_pt_antimatter.empty() ? accRes.acc_ct_per_pt_antimatter.front() : nullptr)
                        : (!accRes.acc_ct_per_pt.empty() ? accRes.acc_ct_per_pt.front() : nullptr);
        if (src) {
            for (size_t i = 0; i < items.size(); ++i) {
                out[i].value = src->GetBinContent(static_cast<int>(i + 1));
                out[i].error = src->GetBinError(static_cast<int>(i + 1));
                if (out[i].value <= 0.0) out[i].value = 1.0;
            }
        }
        accRes.Clear();
        return out;
    }

    auto accRes = AcceptanceHelper::ComputeAcceptanceFlexible(
        mcNode,
        std::vector<double>{},
        std::vector<double>{edges},
        std::vector<std::vector<double>>{},
        std::vector<double>{},
        std::vector<std::vector<double>>{},
        cfg.mcEfficiencySelection,
        std::vector<std::string>{},
        std::vector<std::vector<std::string>>{},
        cfg.mcAcceptanceRequireTwoBody);
    TH1D *src = (cfg.isMatter == "matter") ? accRes.acc_ct_matter
              : (cfg.isMatter == "antimatter") ? accRes.acc_ct_antimatter
              : accRes.acc_ct_both;
    if (src) {
        for (size_t i = 0; i < items.size(); ++i) {
            out[i].value = src->GetBinContent(static_cast<int>(i + 1));
            out[i].error = src->GetBinError(static_cast<int>(i + 1));
            if (out[i].value <= 0.0) out[i].value = 1.0;
        }
    }
    accRes.Clear();
    return out;
}

inline std::vector<double> ComputeAcceptancePerBin(const BinningCorrectionConfig &cfg,
                                                   const std::vector<BinPlanItem> &items,
                                                   const std::vector<double> &edges,
                                                   const std::string &mcFileForAcceptance,
                                                   const PtCtAcceptanceCache *ptCtCache = nullptr,
                                                   const RadCtAcceptanceCache *radCtCache = nullptr,
                                                   const SpectrumAcceptanceCache *spectrumCache = nullptr) {
    const auto withErr = ComputeAcceptancePerBinWithErrors(cfg, items, edges, mcFileForAcceptance, ptCtCache, radCtCache, spectrumCache);
    std::vector<double> out;
    out.reserve(withErr.size());
    for (const auto &v : withErr) out.push_back(v.value);
    return out;
}

}
