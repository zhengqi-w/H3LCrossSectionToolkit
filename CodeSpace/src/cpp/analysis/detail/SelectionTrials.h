#pragma once

#include "Dependencies.h"
#include "RunConfiguration.h"

namespace UnifiedAnalysis { namespace {

std::vector<std::pair<double, double>> LoadScoreEfficiencyArray(const std::string &path) {
    std::vector<std::pair<double, double>> rows;
    if (path.empty()) return rows;
    std::ifstream ifs(path);
    if (!ifs.is_open()) return rows;

    double score = 0.0;
    double eff = 0.0;
    while (ifs >> score >> eff) {
        rows.emplace_back(score, eff);
    }
    return rows;
}

struct BdtCandidate {
    double score{0.0};
    double efficiency{0.0};
};

std::vector<BdtCandidate> BuildBdtCandidates(double wpScore,
                                             double wpEff,
                                             int totalPoints,
                                             const std::vector<std::pair<double, double>> &arr) {
    std::vector<BdtCandidate> out;
    if (totalPoints <= 1 || arr.empty()) {
        out.push_back({wpScore, wpEff});
        return out;
    }

    size_t centerIdx = 0;
    double bestDiff = std::numeric_limits<double>::max();
    for (size_t i = 0; i < arr.size(); ++i) {
        double diff = std::abs(arr[i].first - wpScore);
        if (diff < bestDiff) {
            bestDiff = diff;
            centerIdx = i;
        }
    }

    out.push_back({arr[centerIdx].first, arr[centerIdx].second});
    size_t left = centerIdx;
    size_t right = centerIdx;
    while (out.size() < static_cast<size_t>(totalPoints)) {
        bool progressed = false;
        if (left > 0) {
            --left;
            out.push_back({arr[left].first, arr[left].second});
            progressed = true;
            if (out.size() >= static_cast<size_t>(totalPoints)) break;
        }
        if (right + 1 < arr.size()) {
            ++right;
            out.push_back({arr[right].first, arr[right].second});
            progressed = true;
        }
        if (!progressed) break;
    }
    return out;
}

std::vector<std::tuple<size_t, size_t, size_t>> BuildTrailCombos(size_t nBdt, size_t nBkg, size_t nSig) {
    std::vector<std::tuple<size_t, size_t, size_t>> combos;
    combos.reserve(nBdt * nBkg * nSig);
    for (size_t i = 0; i < nBdt; ++i) {
        for (size_t j = 0; j < nBkg; ++j) {
            for (size_t k = 0; k < nSig; ++k) {
                combos.emplace_back(i, j, k);
            }
        }
    }
    return combos;
}

BinningCorrectionConfig BuildCorrectionConfig(const RunConfig &runCfg) {
    BinningCorrectionConfig cfg;
    cfg.mode = runCfg.mode;
    cfg.isMatter = runCfg.isMatter;
    cfg.eventSignalLossMethod = runCfg.eventSignalLossMethod;
    cfg.mcTree = runCfg.mcTree;
    cfg.absorptionTree = runCfg.absorptionTree;
    cfg.mcFileForAcceptance = runCfg.mcFileForAcceptance;
    cfg.mcFilesForAcceptance = runCfg.mcFilesForAcceptance;
    cfg.mcFileWeights = runCfg.mcFileWeights;
    cfg.mcFileWeightsByCentrality = runCfg.mcFileWeightsByCentrality;
    cfg.mcFileForAbsorption = runCfg.mcFileForAbsorption;
    if (!IsAbsorptionCorrectionEnabled(runCfg)) {
        cfg.mcFileForAbsorption.clear();
    }
    cfg.mcEfficiencySelection = JoinSelectionParts({runCfg.basicSelectionDataForMcEff,
                                                    runCfg.additionalDataSelectionGeneral,
                                                    runCfg.additionalDataSelection});
    cfg.mcAcceptanceRequireTwoBody = runCfg.mcAcceptanceRequireTwoBody;
    cfg.mcAcceptanceConstrainDenominatorOuterBin = runCfg.mcAcceptanceConstrainDenominatorOuterBin;
    cfg.useCalibratedItsNsigma = runCfg.useCalibratedItsNsigma;
    cfg.calibratedItsMcSignalParameters = runCfg.calibratedItsMcSignalParameters;
    cfg.calibratedItsMcRelativeResolution = runCfg.calibratedItsMcRelativeResolution;
    cfg.calibratedItsMcSignalParametersByFile = runCfg.calibratedItsMcSignalParametersByFile;
    cfg.calibratedItsMcRelativeResolutionByFile = runCfg.calibratedItsMcRelativeResolutionByFile;
    cfg.originalCtaoAbsorption = runCfg.originalCtaoAbsorption;
    cfg.cenBins = runCfg.cenBins;
    cfg.ptBinsByCentrality = runCfg.ptBinsByCentrality;
    cfg.topologySelectionsByCentrality = runCfg.topologySelectionsByCentrality;
    cfg.useSpectrumMcCentralityOverrides = runCfg.useSpectrumMcCentralityOverrides;
    cfg.spectrumMcCentralityOverrides = runCfg.spectrumMcCentralityOverrides;
    cfg.ptBins = runCfg.ptBins;
    cfg.ctBinsByPt = runCfg.ctBinsByPt;
    cfg.radBins = runCfg.radBins;
    cfg.ctBinsByRad = runCfg.ctBinsByRad;
    return cfg;
}

struct SysBinArtifacts {
    std::string subBinName;
    std::unique_ptr<TH1D> hCorrDist;
    std::unique_ptr<TH1D> hTrailBdtEff;
    std::unique_ptr<TH1D> hCorrVsAbso;
    std::vector<double> acceptedCorrValues;
    std::vector<double> corrValuesByTrial;
    std::vector<double> acceptedCorrValuesByTrial;
    std::vector<std::string> trialVariationKeys;
    std::vector<std::unique_ptr<RooPlot>> trailFrames;
    std::unique_ptr<TCanvas> cCorrDist;
    std::unique_ptr<TCanvas> cCorrVsAbso;
    double selectionRms{0.0};
    double absorptionRms{0.0};
};

} // namespace
} // namespace UnifiedAnalysis
