#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

void IntegratedYieldStudy::MeasuredAndStatisticalYield() {
    yNom = ComputeHybridIntegral(h, fNom.get(), cfg, measuredEdges);
    const double yMeasured = ComputeHistogramIntegral(h);
    const double yExtrap = ComputeExtrapolatedIntegral(fNom.get(), h, cfg, measuredEdges);
    const double yStatHist = ComputeHistogramIntegralError(h);
    std::vector<std::pair<double, double>> statFitRanges = BuildExtrapolationRanges(h, cfg, measuredEdges);
    double yStatFit = ComputeFitIntegralErrorFromCovariance(fNom.get(),
                                                            nominalFitResult,
                                                            statFitRanges);
    const double yAbs = std::abs(yNom);
    const double yExtrapAbs = std::abs(yExtrap);
    const double relMeasuredStat = (std::abs(yMeasured) > 0.0) ? yStatHist / std::abs(yMeasured) : 0.0;
    const double yStatFitFallback = yExtrapAbs * relMeasuredStat;
    const bool rejectFitCovStat =
        std::isfinite(yStatFit) &&
        ((cfg.statFitCovMaxFraction > 0.0 && yAbs > 0.0 && yStatFit > cfg.statFitCovMaxFraction * yAbs) ||
         (yExtrapAbs > 0.0 && yStatFit > yExtrapAbs));
    const bool invalidFitCovStat = !std::isfinite(yStatFit) || yStatFit < 0.0;
    std::string statFitMethod = "fitCov";
    if (invalidFitCovStat || rejectFitCovStat) {
        yStatFit = yStatFitFallback;
        statFitMethod = invalidFitCovStat ? "measuredRelFallback(invalidCov)"
                                          : "measuredRelFallback(unstableCov)";
    }
    yStat = std::hypot(yStatHist, yStatFit);
    std::cout << "[Info] IntegralYield: stat error for " << input.groupTag
              << " hist=" << yStatHist
              << ", extrapStat=" << yStatFit
              << ", extrapStatMethod=" << statFitMethod
              << ", fitCovMaxFraction=" << cfg.statFitCovMaxFraction
              << ", measured=" << yMeasured
              << ", extrapolated=" << yExtrap
              << ", used=" << yStat
              << " (measured bins summed directly; extrapolated stat uses fit covariance only when stable)"
              << std::endl;

    out.value = yNom;
    out.statErr = yStat;
    out.fNominal = std::move(fNom);
    {
        auto rows = BuildIntegralFitParameterRows(usedNominalName,
                                                  out.fNominal.get(),
                                                  activeFitFuncParameters,
                                                  &nominalFitResult,
                                                  true,
                                                  false,
                                                  false);
        out.fitParameterRows.insert(out.fitParameterRows.end(),
                                    std::make_move_iterator(rows.begin()),
                                    std::make_move_iterator(rows.end()));
    }
}

} // namespace UnifiedAnalysis::integral_detail
