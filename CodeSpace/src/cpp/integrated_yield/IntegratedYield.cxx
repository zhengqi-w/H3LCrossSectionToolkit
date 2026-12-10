#include "NominalFit.h"
#include "MeasuredAndStatisticalYield.h"
#include "FunctionChoice.h"
#include "Extrapolation.h"
#include "Absorption.h"
#include "SelectionTrials.h"
#include "Summary.h"


namespace UnifiedAnalysis {
namespace integral_detail {
IntegralYieldResult IntegratedYieldStudy::Run() {
    if (!NominalFit()) return std::move(out);
    MeasuredAndStatisticalYield();
    FunctionChoice();
    Extrapolation();
    Absorption();
    SelectionTrials();
    Summary();
    return std::move(out);
}
} // namespace integral_detail

IntegralYieldResult ComputeIntegralYield(const IntegralYieldInput &input,
                                       const IntegralYieldConfig &cfg,
                                       int randomSeed) {
    return integral_detail::IntegratedYieldStudy(input, cfg, randomSeed).Run();
}
} // namespace UnifiedAnalysis
