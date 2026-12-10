#pragma once

#include "Dependencies.h"
#include "CandidateQA.h"
#include "ChargeCapture.h"

namespace UnifiedAnalysis { namespace {

struct IntegralSummaryRow {
    double cenMin{0.0};
    double cenMax{0.0};
    double value{0.0};
    double statErr{0.0};
    double systExtrap{0.0};
    double systFitFunc{0.0};
    double systAbsorption{0.0};
    double systTrails{0.0};
    double systBranching{0.0};
    double systTotal{0.0};
};

struct IntegralFitParameterSummaryRow {
    double cenMin{0.0};
    double cenMax{0.0};
    IntegralFitParameterRow fitRow;
};


struct MotherBinOverviewEntry {
    std::string directory;
    std::string label;
    double lowerBound{0.0};
};

struct SpectrumRunState {
    PtCtAcceptanceCache ptCtAccCache;
    RadCtAcceptanceCache radCtAccCache;
    PtCtAbsorptionCache ptCtAbsoCache;
    RadCtAbsorptionCache radCtAbsoCache;
    SpectrumAcceptanceCache spectrumAccCache;
    SpectrumEventSignalLossCache spectrumEvtSigLossCache;
    std::unordered_map<std::string, std::shared_ptr<ROOT::RDataFrame>> rdfCache;
    std::vector<std::string> onTheFlyQaColumns;
    OnTheFlyChecksAccumulator onTheFlyAccumulator;
    std::ofstream trailLog;
    std::unique_ptr<TH1D> hTauPerPt;
    std::unique_ptr<TH1D> hTauPerRad;
    std::unique_ptr<TH1D> hExpChi2NdfPerPt;
    std::unique_ptr<TH1D> hExpChi2NdfPerRad;
    std::vector<IntegralSummaryRow> integralSummaryRows;
    std::vector<IntegralFitParameterSummaryRow> integralFitParameterRows;
    std::vector<MeanPtCentralityResult> meanPtSummaryRows;
    std::vector<MotherBinOverviewEntry> daughterDistributionGroups;
    double totalRawOverNevts{0.0};
    double totalEventsOverNevts{0.0};
    double totalRawErr2OverNevts{0.0};
};

struct SpectrumRunContext {
    const GeneralHelper::Json &cfg;
    const RunConfig &runCfg;
    const BinningCorrectionConfig &corrCfg;
    const std::string &modeName;
    const std::string &outputDir;
    const std::string &csvPath;
    const std::string &integratedYieldCsvPath;
    bool captureOnly;
    const std::string &frozenAbsorptionFile;
    const std::map<std::string, FrozenAbsorptionGroup> &frozenAbsorptionGroups;
    bool isSpectrumMode;
    bool isLifetimeMode;
    bool applyBrSystematic;
    const std::string &periodTag;
    TFile &fout;
    SpectrumRatioCapture *ratioCapture;
};

} // namespace
} // namespace UnifiedAnalysis
