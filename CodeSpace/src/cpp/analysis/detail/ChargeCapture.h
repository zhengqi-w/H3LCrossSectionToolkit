#pragma once

#include "Dependencies.h"

namespace UnifiedAnalysis { namespace {

struct RatioCapturedBin {
    std::vector<double> acceptedCorrValuesByTrial;
    std::vector<std::string> trialVariationKeys;
};

struct RatioCapturedGroup {
    std::unique_ptr<TH1D> hRaw;
    std::unique_ptr<TH1D> hCorrected;
    std::vector<RatioCapturedBin> bins;
    std::vector<std::unique_ptr<TH1D>> absorptionVariants;
    std::vector<std::string> absorptionVariantLabels;
    std::vector<std::unique_ptr<RooPlot>> fitFrames;
};

struct SpectrumRatioCapture {
    std::map<std::string, RatioCapturedGroup> groups;
};

} // namespace
} // namespace UnifiedAnalysis
