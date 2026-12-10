#pragma once

#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1.h>
#include <TNamed.h>

#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace UnifiedAnalysis {

// A Gaussian width is only an optional summary of an existing trial/toy
// distribution. Reject unreliable fits and preserve that distribution's RMS.
// These quality thresholds do not define a confidence interval or alter trials.
struct GaussianUncertaintyPolicy {
    static constexpr double maxRelativeSigmaError = 0.5;
    static constexpr double minSigmaOverRms = 0.5;
    static constexpr double maxSigmaOverRms = 2.0;
    static constexpr double maxMeanShiftOverRms = 1.0;
    static constexpr double parameterLimitFraction = 1e-3;
};

struct GaussianUncertaintyDecision {
    bool accepted{false};
    std::string reason{"not_evaluated"};
    std::string estimator{"rms"};
    double uncertainty{std::numeric_limits<double>::quiet_NaN()};
    int fitStatus{-1};
    int covarianceStatus{-1};
    int ndf{-1};
    double chi2Ndf{std::numeric_limits<double>::infinity()};
    double amplitude{std::numeric_limits<double>::quiet_NaN()};
    double mean{std::numeric_limits<double>::quiet_NaN()};
    double sigma{std::numeric_limits<double>::quiet_NaN()};
    double sigmaError{std::numeric_limits<double>::quiet_NaN()};
    double relativeSigmaError{std::numeric_limits<double>::quiet_NaN()};
    double histogramMean{std::numeric_limits<double>::quiet_NaN()};
    double histogramRms{std::numeric_limits<double>::quiet_NaN()};
    double sigmaOverRms{std::numeric_limits<double>::quiet_NaN()};
    double meanShiftOverRms{std::numeric_limits<double>::quiet_NaN()};
    bool parameterAtLimit{false};
};

inline GaussianUncertaintyDecision EvaluateGaussianUncertainty(
    const TFitResultPtr &fitRes,
    const TF1 *function,
    const TH1 *histogram,
    double maxChi2Ndf) {
    GaussianUncertaintyDecision out;
    std::vector<std::string> reasons;
    const auto reject = [&](const char *reason) { reasons.emplace_back(reason); };
    out.fitStatus = static_cast<int>(fitRes);
    if (fitRes.Get()) out.covarianceStatus = fitRes->CovMatrixStatus();
    else reject("missing_fit_result");
    if (out.fitStatus != 0) reject("fit_status");
    if (out.covarianceStatus != 3) reject("covariance");

    if (histogram) {
        out.histogramMean = histogram->GetMean();
        out.histogramRms = histogram->GetRMS();
        out.uncertainty = out.histogramRms;
        if (!std::isfinite(out.histogramMean) ||
            !std::isfinite(out.histogramRms) || out.histogramRms <= 0.0) {
            reject("invalid_histogram_moments");
        }
    } else {
        reject("missing_histogram");
    }

    if (!function || function->GetNpar() < 3) {
        reject("missing_function");
    } else {
        out.ndf = function->GetNDF();
        if (out.ndf <= 0) reject("ndf");
        else out.chi2Ndf = function->GetChisquare() / static_cast<double>(out.ndf);
        if (!std::isfinite(out.chi2Ndf) || out.chi2Ndf < 0.0 ||
            std::isnan(maxChi2Ndf) || out.chi2Ndf > maxChi2Ndf) {
            reject("chi2");
        }
        out.amplitude = function->GetParameter(0);
        out.mean = function->GetParameter(1);
        out.sigma = function->GetParameter(2);
        out.sigmaError = function->GetParError(2);
        if (!std::isfinite(out.amplitude) || out.amplitude <= 0.0) reject("amplitude");
        if (!std::isfinite(out.mean)) reject("mean");
        if (!std::isfinite(out.sigma) || out.sigma <= 0.0) reject("sigma");
        if (!std::isfinite(out.sigmaError) || out.sigmaError <= 0.0) reject("sigma_error");
        if (std::isfinite(out.sigma) && out.sigma > 0.0 &&
            std::isfinite(out.sigmaError) && out.sigmaError > 0.0) {
            out.relativeSigmaError = out.sigmaError / out.sigma;
            if (!std::isfinite(out.relativeSigmaError) ||
                out.relativeSigmaError > GaussianUncertaintyPolicy::maxRelativeSigmaError) {
                reject("sigma_relative_error");
            }
        }
        // ROOT's predefined gaus can install an automatic sigma limit. Check
        // every active finite parameter range, including such implicit limits.
        for (int ip = 0; ip < function->GetNpar(); ++ip) {
            double low = 0.0, high = 0.0;
            function->GetParLimits(ip, low, high);
            const double value = function->GetParameter(ip);
            const double span = high - low;
            if (!std::isfinite(low) || !std::isfinite(high) || !std::isfinite(span) ||
                !(span > 0.0) || !std::isfinite(value)) continue;
            const double margin = GaussianUncertaintyPolicy::parameterLimitFraction * span;
            if (value - low <= margin || high - value <= margin) out.parameterAtLimit = true;
        }
        if (out.parameterAtLimit) reject("parameter_limit");
        if (std::isfinite(out.histogramRms) && out.histogramRms > 0.0) {
            out.sigmaOverRms = out.sigma / out.histogramRms;
            out.meanShiftOverRms = std::abs(out.mean - out.histogramMean) / out.histogramRms;
            if (!std::isfinite(out.sigmaOverRms) ||
                out.sigmaOverRms < GaussianUncertaintyPolicy::minSigmaOverRms ||
                out.sigmaOverRms > GaussianUncertaintyPolicy::maxSigmaOverRms) reject("sigma_rms_ratio");
            if (!std::isfinite(out.meanShiftOverRms) ||
                out.meanShiftOverRms > GaussianUncertaintyPolicy::maxMeanShiftOverRms) reject("mean_shift");
        }
    }
    out.accepted = reasons.empty();
    if (out.accepted) {
        out.reason = "accepted";
        out.estimator = "gaussian";
        out.uncertainty = out.sigma;
    } else {
        out.reason.clear();
        for (const auto &reason : reasons) {
            if (!out.reason.empty()) out.reason += ',';
            out.reason += reason;
        }
    }
    return out;
}

inline std::string FormatGaussianUncertaintyDecision(const GaussianUncertaintyDecision &decision) {
    std::ostringstream out;
    out << std::setprecision(17)
        << "accepted=" << (decision.accepted ? 1 : 0)
        << " estimator=" << decision.estimator << " reason=" << decision.reason
        << " uncertainty=" << decision.uncertainty
        << " fit_status=" << decision.fitStatus << " covariance_status=" << decision.covarianceStatus
        << " ndf=" << decision.ndf << " chi2_ndf=" << decision.chi2Ndf
        << " amplitude=" << decision.amplitude << " mean=" << decision.mean
        << " sigma=" << decision.sigma << " sigma_error=" << decision.sigmaError
        << " relative_sigma_error=" << decision.relativeSigmaError
        << " histogram_mean=" << decision.histogramMean << " histogram_rms=" << decision.histogramRms
        << " sigma_over_rms=" << decision.sigmaOverRms << " mean_shift_over_rms=" << decision.meanShiftOverRms
        << " parameter_at_limit=" << (decision.parameterAtLimit ? 1 : 0)
        << " max_relative_sigma_error=" << GaussianUncertaintyPolicy::maxRelativeSigmaError
        << " sigma_rms_min=" << GaussianUncertaintyPolicy::minSigmaOverRms
        << " sigma_rms_max=" << GaussianUncertaintyPolicy::maxSigmaOverRms
        << " mean_shift_rms_max=" << GaussianUncertaintyPolicy::maxMeanShiftOverRms
        << " parameter_limit_fraction=" << GaussianUncertaintyPolicy::parameterLimitFraction;
    return out.str();
}

inline std::unique_ptr<TNamed> MakeGaussianUncertaintyDiagnostics(
    const std::string &name, const GaussianUncertaintyDecision &decision) {
    auto out = std::make_unique<TNamed>(name.c_str(), FormatGaussianUncertaintyDecision(decision).c_str());
    out->SetBit(TObject::kCanDelete);
    return out;
}

} // namespace UnifiedAnalysis
