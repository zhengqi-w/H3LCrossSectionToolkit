#pragma once

#include "Dependencies.h"
#include "Groups.h"

namespace UnifiedAnalysis { namespace {

struct CorrectedCountsResult {
    double value{0.0};
    double error{0.0};
    double bdtEfficiency{1.0};
    double acceptance{1.0};
    double absorption{1.0};
    double eventLoss{1.0};
    double eventSplitting{1.0};
    double signalLoss{1.0};
    double branchingRatio{1.0};
    double deltaRapidity{1.0};
    double matterRatio{1.0};
    double nEvents{1.0};
    double binWidth{1.0};
};

CorrectedCountsResult ComputeCorrectedCounts(const std::string &mode,
                                             const BinPlanItem &item,
                                             const GeneralHelper::MassFitResult &fitRes,
                                             double acc,
                                             double abso,
                                             double bdtEff,
                                             double eventLoss,
                                             double eventSplitting,
                                             double signalLoss,
                                             double nEvents,
                                             double branchingRatio,
                                             double deltaRap,
                                             const std::string &isMatter,
                                             bool addAbsorptionCorrectionPtCt) {
    const double eff = (bdtEff > 0.0) ? bdtEff : 1.0;
    const double accVal = (acc > 0.0) ? acc : 1.0;
    const double absoVal = (abso > 0.0) ? abso : 1.0;
    const double raw = fitRes.signal;
    const double rawErr = fitRes.signalErr;

    CorrectedCountsResult out;
    out.bdtEfficiency = eff;
    out.acceptance = accVal;
    out.absorption = absoVal;
    out.eventLoss = (eventLoss > 0.0) ? eventLoss : 1.0;
    out.eventSplitting = (eventSplitting > 0.0) ? eventSplitting : 1.0;
    out.signalLoss = (signalLoss > 0.0) ? signalLoss : 1.0;

    if (mode == "bdt_spectrum" || mode == "topology_spectrum") {
        const double lossCorr = out.eventLoss / out.signalLoss;
        const double base = raw / accVal / absoVal / eff * lossCorr;
        const double baseErr = rawErr / accVal / absoVal / eff * lossCorr;
        const double binWidth = item.ptMax - item.ptMin;
        const double matterRatio = (isMatter == "both") ? 2.0 : 1.0;
        const double norm = std::max(1.0, nEvents) * std::max(1e-12, branchingRatio) * std::max(1e-12, deltaRap) *
                            std::max(1e-12, binWidth) * matterRatio;
        out.value = base / norm;
        out.error = baseErr / norm;
        out.branchingRatio = std::max(1e-12, branchingRatio);
        out.deltaRapidity = std::max(1e-12, deltaRap);
        out.matterRatio = matterRatio;
        out.nEvents = std::max(1.0, nEvents);
        out.binWidth = std::max(1e-12, binWidth);
        return out;
    } else if (mode == "ct_single") {
        const double binWidth = item.ctMax - item.ctMin;
        const double absoFactor = addAbsorptionCorrectionPtCt ? absoVal : 1.0;
        const double base = raw / accVal / absoFactor / eff;
        const double baseErr = rawErr / accVal / absoFactor / eff;
        out.value = base / std::max(1e-12, binWidth);
        out.error = baseErr / std::max(1e-12, binWidth);
        out.absorption = absoFactor;
        out.binWidth = std::max(1e-12, binWidth);
        return out;
    } else if (mode == "pt_ct" || mode == "rad_ct") {
        const double binwidthCt = item.ctMax - item.ctMin;
        const double absoFactor = addAbsorptionCorrectionPtCt ? absoVal : 1.0;
        const double base = raw / accVal / absoFactor / eff;
        const double baseErr = rawErr / accVal / absoFactor / eff;
        out.value = base / std::max(1e-12, binwidthCt);
        out.error = baseErr / std::max(1e-12, binwidthCt);
        out.absorption = absoFactor;
        out.binWidth = std::max(1e-12, binwidthCt);
        return out;
    }
    return out;
}

} // namespace
} // namespace UnifiedAnalysis
