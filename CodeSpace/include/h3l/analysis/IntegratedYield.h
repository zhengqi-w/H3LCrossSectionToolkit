#pragma once

#include "h3l/analysis/IntegralTypes.h"
#include "h3l/fitting/SpectrumFunctions.h"

namespace UnifiedAnalysis {

IntegralYieldResult ComputeIntegralYield(const IntegralYieldInput &input,
                                         const IntegralYieldConfig &cfg,
                                         int randomSeed = 42);

} // namespace UnifiedAnalysis
