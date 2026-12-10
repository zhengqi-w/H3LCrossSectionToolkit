#ifndef ANALYSIS_ENGINE_H
#define ANALYSIS_ENGINE_H

#include "h3l/config/Json.h"
#include "h3l/core/Threads.h"
#include "h3l/binning/BinPlan.h"
#include "h3l/binning/BinPlanBuilder.h"
#include "h3l/qa/ChecksConfig.h"
#include "h3l/qa/ChecksEngine.h"
#include "h3l/output/RunSummary.h"
#include "h3l/analysis/ModePolicy.h"
#include "h3l/analysis/WorkflowRunner.h"

#include <string>

namespace UnifiedAnalysis {

class AnalysisEngine {
public:
    int Run(const std::string &configPath, const std::string &modeOverride = "") const;

private:
    static std::string ResolveMode(const GeneralHelper::Json &cfg, const std::string &overrideMode);
    static ChecksConfig BuildChecksConfig(const GeneralHelper::Json &cfg);
};

} // namespace UnifiedAnalysis

#endif // ANALYSIS_ENGINE_H
