#pragma once

#include "h3l/corrections/Acceptance.h"
#include "h3l/corrections/Absorption.h"
#include "h3l/corrections/EventSignalLoss.h"
#include "h3l/core/GeneralHelper.h"
#include "h3l/binning/BinPlan.h"

#include <ROOT/RDataFrame.hxx>
#include <TChain.h>
#include <TFile.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace UnifiedAnalysis {

struct BinningCorrectionConfig {
    std::string mode;
    std::string isMatter;
    std::string eventSignalLossMethod{"multiplicity"};
    std::string mcTree;
    std::string absorptionTree;
    std::string mcFileForAcceptance;
    std::vector<std::string> mcFilesForAcceptance;
    std::vector<double> mcFileWeights;
    std::vector<std::vector<double>> mcFileWeightsByCentrality;
    std::string mcFileForAbsorption;
    std::string mcEfficiencySelection;
    bool mcAcceptanceRequireTwoBody{true};
    bool mcAcceptanceConstrainDenominatorOuterBin{true};
    bool useCalibratedItsNsigma{false};
    std::vector<double> calibratedItsMcSignalParameters;
    double calibratedItsMcRelativeResolution{0.10};
    std::vector<std::vector<double>> calibratedItsMcSignalParametersByFile;
    std::vector<double> calibratedItsMcRelativeResolutionByFile;
    double originalCtaoAbsorption{7.6};
    std::vector<double> cenBins;
    std::vector<std::vector<double>> ptBinsByCentrality;
    std::vector<std::vector<std::string>> topologySelectionsByCentrality;
    struct SpectrumMcCentralityOverride {
        double targetMin{0.0};
        double targetMax{0.0};
        double sourceMin{0.0};
        double sourceMax{0.0};
    };
    bool useSpectrumMcCentralityOverrides{false};
    std::vector<SpectrumMcCentralityOverride> spectrumMcCentralityOverrides;
    std::vector<double> ptBins;
    std::vector<std::vector<double>> ctBinsByPt;
    std::vector<double> radBins;
    std::vector<std::vector<double>> ctBinsByRad;
};

inline BinningCorrectionConfig ConfigForAcceptanceFile(const BinningCorrectionConfig &cfg,
                                                       size_t fileIndex) {
    auto out = cfg;
    if (fileIndex < cfg.calibratedItsMcSignalParametersByFile.size() &&
        cfg.calibratedItsMcSignalParametersByFile[fileIndex].size() == 3) {
        out.calibratedItsMcSignalParameters = cfg.calibratedItsMcSignalParametersByFile[fileIndex];
    }
    if (fileIndex < cfg.calibratedItsMcRelativeResolutionByFile.size() &&
        cfg.calibratedItsMcRelativeResolutionByFile[fileIndex] > 0.0) {
        out.calibratedItsMcRelativeResolution = cfg.calibratedItsMcRelativeResolutionByFile[fileIndex];
    }
    return out;
}

struct PtCtAcceptanceCache {
    bool ready{false};
    std::vector<double> ptBins;
    std::vector<std::vector<double>> valuesByPt;
    std::vector<std::vector<double>> genCountsByPt;
    std::vector<std::vector<double>> errorsByPt;
};

struct RadCtAcceptanceCache {
    bool ready{false};
    std::vector<double> radBins;
    std::vector<std::vector<double>> valuesByRad;
    std::vector<std::vector<double>> genCountsByRad;
    std::vector<std::vector<double>> errorsByRad;
};

struct PtCtAbsorptionCache {
    bool ready{false};
    std::vector<double> ptBins;
    std::vector<std::vector<double>> valuesByPt;
};

struct RadCtAbsorptionCache {
    bool ready{false};
    std::vector<double> radBins;
    std::vector<std::vector<double>> valuesByRad;
};

struct BinValueWithError {
    double value{1.0};
    double error{0.0};
};

struct SpectrumAcceptanceCache {
    bool ready{false};
    std::vector<double> cenBins;
    std::vector<std::vector<double>> ptBinsByCentrality;
    std::vector<std::vector<BinValueWithError>> valuesByCentrality;
    std::vector<std::vector<double>> genCountsByCentrality;
};

struct SpectrumEventSignalLossCache {
    bool ready{false};
    std::vector<double> cenBins;
    std::vector<std::vector<double>> ptBinsByCentrality;
    std::vector<bool> applyCorrectionByCentrality;
    std::vector<std::vector<BinValueWithError>> eventLossByCentrality;
    std::vector<std::vector<BinValueWithError>> eventSplittingByCentrality;
    std::vector<std::vector<BinValueWithError>> signalLossByCentrality;
};

}
