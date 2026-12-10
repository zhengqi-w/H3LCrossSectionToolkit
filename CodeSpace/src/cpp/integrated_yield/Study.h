#pragma once

#include "h3l/analysis/IntegratedYield.h"
#include "h3l/plotting/IntegralLabels.h"

namespace UnifiedAnalysis {
namespace integral_detail {

class IntegratedYieldStudy {
public:
    IntegratedYieldStudy(const IntegralYieldInput &source, const IntegralYieldConfig &settings, int seed)
        : input(source), cfg(settings), randomSeed(seed) {}

    IntegralYieldResult Run();

private:
    bool NominalFit();
    void MeasuredAndStatisticalYield();
    void FunctionChoice();
    void Extrapolation();
    void Absorption();
    void SelectionTrials();
    void Summary();

    const IntegralYieldInput &input;
    const IntegralYieldConfig &cfg;
    int randomSeed;
    IntegralYieldResult out;
    TH1D *h{nullptr};
    double histMin{0.0};
    double histMax{0.0};
    double fitMin{0.0};
    double fitMax{0.0};
    const std::vector<double> *measuredEdges{nullptr};
    double measuredMin{0.0};
    double measuredMax{0.0};
    std::map<std::string, SpectrumFunctionConfig> activeFitFuncParameters;
    std::vector<std::string> activeFitFuncCandidates;
    std::string activeNominalFitFunc;
    std::unique_ptr<TF1> fNom;
    std::string usedNominalName;
    TFitResultPtr nominalFitResult;
    double yNom{0.0};
    double yStat{0.0};
    std::vector<std::unique_ptr<TGraph>> curveGraphs;
};

} // namespace integral_detail
} // namespace UnifiedAnalysis
