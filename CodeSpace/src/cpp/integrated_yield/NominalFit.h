#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

bool IntegratedYieldStudy::NominalFit() {
    out.cenMin = input.cenMin;
    out.cenMax = input.cenMax;
    if (!input.hCorrected) {
        std::cout << "[Warn] IntegralYield: null corrected histogram for group "
                  << input.groupTag << std::endl;
        return false;
    }

    h = input.hCorrected;
    histMin = h->GetXaxis()->GetXmin();
    histMax = h->GetXaxis()->GetXmax();
    fitMin = (std::isfinite(cfg.fitRangeMin) && std::isfinite(cfg.fitRangeMax) && cfg.fitRangeMax > cfg.fitRangeMin)
                              ? cfg.fitRangeMin
                              : histMin;
    fitMax = (std::isfinite(cfg.fitRangeMin) && std::isfinite(cfg.fitRangeMax) && cfg.fitRangeMax > cfg.fitRangeMin)
                              ? cfg.fitRangeMax
                              : histMax;

    measuredEdges = input.measuredPtEdges.empty() ? nullptr : &input.measuredPtEdges;
    measuredMin = histMin;
    measuredMax = histMax;
    GetMeasuredRange(h, measuredEdges, measuredMin, measuredMax);
    activeFitFuncParameters =
        ResolveCentralityFitFunctionParameters(cfg, input.cenMin, input.cenMax);
    activeFitFuncCandidates =
        ResolveCentralityFitFunctionCandidates(cfg, input.cenMin, input.cenMax);
    activeNominalFitFunc =
        ResolveCentralityNominalFitFunction(cfg, input.cenMin, input.cenMax);
    const bool fixEnabled = IsFitFixEnabledForCentrality(cfg, input.cenMin, input.cenMax);

    std::cout << "[Info] IntegralYield: start group " << input.groupTag
              << " (cen " << input.cenMin << "-" << input.cenMax << "%)"
              << ", nominal=" << activeNominalFitFunc
              << ", fixedPars=" << (fixEnabled ? "enabled" : "disabled")
              << ", doSystematics=" << (cfg.doSystematics ? "true" : "false")
              << ", nTrails=" << cfg.nTrailsForIntegralSyst
              << ", fitRange=[" << fitMin << "," << fitMax << "]"
              << ", integratedYieldRange=[" << cfg.integrateMin << "," << cfg.integrateMax << "]"
              << ", measuredRange=[" << measuredMin << "," << measuredMax << "]"
              << std::endl;

    std::vector<std::string> nominalTryList;
    nominalTryList.push_back(activeNominalFitFunc);
    for (const auto &name : activeFitFuncCandidates) {
        if (std::find(nominalTryList.begin(), nominalTryList.end(), name) == nominalTryList.end()) {
            nominalTryList.push_back(name);
        }
    }
    const std::vector<std::string> defaults = {"fBGBW", "fLevi", "fBoltzmann", "fPtExp", "fTsallisBW", "fLogPolyPt", "fLogPolyMt"};
    for (const auto &name : defaults) {
        if (std::find(nominalTryList.begin(), nominalTryList.end(), name) == nominalTryList.end()) {
            nominalTryList.push_back(name);
        }
    }

    for (const auto &tryName : nominalTryList) {
        TFitResultPtr fitRes;
        auto fTry = FitSpectrumFunctionBestSeed(h,
                                                tryName,
                                                input.groupTag + "_nominal_" + tryName,
                                                activeFitFuncParameters,
                                                fitMin,
                                                fitMax,
                                                &fitRes,
                                                cfg.useMinosErrors,
                                                &cfg);
        if (!fTry) {
            std::cout << "[Warn] IntegralYield: nominal fit failed with " << tryName
                      << " for group " << input.groupTag << std::endl;
            continue;
        }
        usedNominalName = tryName;
        nominalFitResult = fitRes;
        fNom = std::move(fTry);
        break;
    }
    if (!fNom) {
        std::cout << "[Error] IntegralYield: all nominal fit candidates failed for group "
                  << input.groupTag << std::endl;
        return false;
    }
    return true;
}

} // namespace UnifiedAnalysis::integral_detail
