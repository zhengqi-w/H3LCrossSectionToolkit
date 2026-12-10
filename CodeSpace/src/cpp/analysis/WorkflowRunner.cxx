#include "h3l/analysis/WorkflowRunner.h"
#include "detail/RatioWorkflow.h"

namespace UnifiedAnalysis {

int UnifiedTaskRunner::RunBdtSpectrum(const GeneralHelper::Json &cfg, const BinPlan &plan) const {
    RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
    RooMsgService::instance().setSilentMode(true);
    const auto analysis = cfg.value("analysis", GeneralHelper::Json::object());
    const auto bdtSpectrum = analysis.value("bdt_spectrum", GeneralHelper::Json::object());
    const auto modeProfiles = analysis.value("mode_profiles", GeneralHelper::Json::object());
    const auto bdtSpectrumProfile = modeProfiles.value("bdt_spectrum", GeneralHelper::Json::object());
    const bool processRatio = bdtSpectrum.value("process_matter_antimatter_ratio",
                              bdtSpectrumProfile.value("process_matter_antimatter_ratio", false));
    if (processRatio) {
        return RunMatterAntimatterRatioMode(cfg, plan);
    }
    return RunSpectrumMode(cfg, plan, "bdt_spectrum");
}

int UnifiedTaskRunner::RunTopologySpectrum(const GeneralHelper::Json &cfg, const BinPlan &plan) const {
    RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
    RooMsgService::instance().setSilentMode(true);
    return RunSpectrumMode(cfg, plan, "topology_spectrum");
}

int UnifiedTaskRunner::RunCtExtraction(const GeneralHelper::Json &cfg, const BinPlan &plan) const {
    RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
    RooMsgService::instance().setSilentMode(true);
    return RunSpectrumMode(cfg, plan, "pt_ct");
}

int UnifiedTaskRunner::RunRadCt(const GeneralHelper::Json &cfg, const BinPlan &plan) const {
    RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
    RooMsgService::instance().setSilentMode(true);
    return RunSpectrumMode(cfg, plan, "rad_ct");
}

int UnifiedTaskRunner::RunCtSingle(const GeneralHelper::Json &cfg, const BinPlan &plan) const {
    RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
    RooMsgService::instance().setSilentMode(true);
    return RunSpectrumMode(cfg, plan, "ct_single");
}

int UnifiedTaskRunner::Run(const GeneralHelper::Json &cfg,
                           const ModePolicy &policy,
                           const BinPlan &plan) const {
    if (policy.mode == "bdt_spectrum") {
        return RunBdtSpectrum(cfg, plan);
    }
    if (policy.mode == "topology_spectrum") {
        return RunTopologySpectrum(cfg, plan);
    }
    if (policy.mode == "pt_ct") {
        return RunCtExtraction(cfg, plan);
    }
    if (policy.mode == "rad_ct") {
        return RunRadCt(cfg, plan);
    }
    if (policy.mode == "ct_single") {
        return RunCtSingle(cfg, plan);
    }
    throw std::runtime_error("UnifiedTaskRunner does not support mode: " + policy.mode);
}

} // namespace UnifiedAnalysis
