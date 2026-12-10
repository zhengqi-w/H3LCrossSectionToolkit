#pragma once

#include <TF1.h>
#include <TFitResult.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <Math/Functor.h>
#include <Math/Integrator.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace UnifiedAnalysis {

struct SpectrumMeanPtResult {
    bool valid{false};
    double ptMin{std::numeric_limits<double>::quiet_NaN()};
    double ptMax{std::numeric_limits<double>::quiet_NaN()};
    double integral{std::numeric_limits<double>::quiet_NaN()};
    double firstMoment{std::numeric_limits<double>::quiet_NaN()};
    double meanPt{std::numeric_limits<double>::quiet_NaN()};
    std::string status{"not-computed"};
    bool statValid{false};
    double statError{std::numeric_limits<double>::quiet_NaN()};
    std::string statStatus{"not-computed"};
};

namespace spectrum_moment_detail {

// The input is dN/dpT: no additional pT or 2*pi weight belongs in its yield.
// EvalPar with a private parameter vector also works for live AliPWGFunc TF1s,
// without changing the fitted function or relying on TF1::Clone's callback.
inline SpectrumMeanPtResult Integrate(TF1 *spectrum, const std::vector<double> &parameters,
                                      double ptMin, double ptMax) {
    SpectrumMeanPtResult out;
    out.ptMin = ptMin;
    out.ptMax = ptMax;
    out.statStatus = "covariance-not-provided";
    if (!spectrum) { out.status = "missing-function"; return out; }
    if (!std::isfinite(ptMin) || !std::isfinite(ptMax) || ptMin < 0.0 || ptMax <= ptMin) {
        out.status = "invalid-range";
        return out;
    }
    for (double value : parameters) {
        if (!std::isfinite(value)) { out.status = "nonfinite-parameter"; return out; }
    }
    // A callback saved as a sampled TF1 has no evaluator outside its saved range.
    if (spectrum->HasSave() && !spectrum->GetFormula() &&
        (ptMin < spectrum->GetXmin() || ptMax > spectrum->GetXmax())) {
        out.status = "outside-stored-function-range";
        return out;
    }
    std::string evaluationStatus;
    auto evaluate = [&](double x) {
        const double value = spectrum->EvalPar(&x, parameters.empty() ? nullptr : parameters.data());
        if (!std::isfinite(value)) evaluationStatus = "nonfinite-spectrum";
        else if (value < 0.0) evaluationStatus = "negative-spectrum";
        return evaluationStatus.empty() ? value : 0.0;
    };
    // Check endpoints as well as interior points; adaptive quadrature alone need
    // not sample endpoints. The quadratic spacing resolves the low-pT shape.
    for (int i = 0; i <= 128; ++i) {
        const double u = static_cast<double>(i) / 128.0;
        evaluate(ptMin + (ptMax - ptMin) * u * u);
        if (!evaluationStatus.empty()) { out.status = evaluationStatus; return out; }
    }
    ROOT::Math::Functor1D yieldFunction([&](double x) { return evaluate(x); });
    ROOT::Math::IntegratorOneDim yieldIntegrator(yieldFunction, ROOT::Math::IntegrationOneDim::kADAPTIVE,
                                                 0.0, 1e-7, 10000);
    out.integral = yieldIntegrator.Integral(ptMin, ptMax);
    if (!evaluationStatus.empty()) { out.status = evaluationStatus; return out; }
    if (yieldIntegrator.Status() != 0 || !std::isfinite(out.integral)) {
        out.status = "yield-integration-failed";
        return out;
    }
    if (out.integral <= 0.0) { out.status = "nonpositive-integral"; return out; }
    ROOT::Math::Functor1D momentFunction([&](double x) { return x * evaluate(x); });
    ROOT::Math::IntegratorOneDim momentIntegrator(momentFunction, ROOT::Math::IntegrationOneDim::kADAPTIVE,
                                                  0.0, 1e-7, 10000);
    out.firstMoment = momentIntegrator.Integral(ptMin, ptMax);
    if (!evaluationStatus.empty()) { out.status = evaluationStatus; return out; }
    if (momentIntegrator.Status() != 0 || !std::isfinite(out.firstMoment)) {
        out.status = "moment-integration-failed";
        return out;
    }
    out.meanPt = out.firstMoment / out.integral;
    if (!std::isfinite(out.meanPt) || out.meanPt < ptMin || out.meanPt > ptMax) {
        out.status = "invalid-mean";
        return out;
    }
    out.valid = true;
    out.status = "ok";
    return out;
}

} // namespace spectrum_moment_detail

// The statistical error is the delta-method propagation g^T C g of the SAME
// fitted function's parameter covariance. It is not an extrapolation or other
// systematic uncertainty. Missing/unusable covariance leaves statError as NaN.
inline SpectrumMeanPtResult ComputeSpectrumMeanPt(TF1 *spectrum, double ptMin, double ptMax,
                                                  const TFitResult *fitResult = nullptr) {
    std::vector<double> parameters;
    if (spectrum) {
        for (int i = 0; i < spectrum->GetNpar(); ++i) parameters.push_back(spectrum->GetParameter(i));
    }
    auto out = spectrum_moment_detail::Integrate(spectrum, parameters, ptMin, ptMax);
    if (!out.valid) { out.statStatus = "mean-unavailable"; return out; }
    if (!fitResult) return out;
    if (!fitResult->IsValid() || fitResult->Status() != 0 || fitResult->CovMatrixStatus() != 3) {
        out.statStatus = "invalid-fit-covariance";
        return out;
    }
    const int npar = spectrum->GetNpar();
    if (npar <= 0 || static_cast<int>(fitResult->NPar()) != npar) {
        out.statStatus = "covariance-parameter-mismatch";
        return out;
    }
    for (int i = 0; i < npar; ++i) {
        const double fitted = fitResult->Parameter(i);
        if (!std::isfinite(fitted) || std::fabs(fitted - parameters[i]) >
            1e-10 * std::max({1.0, std::fabs(fitted), std::fabs(parameters[i])})) {
            out.statStatus = "covariance-parameter-mismatch";
            return out;
        }
    }
    if (spectrum->HasSave() && !spectrum->GetFormula()) {
        out.statStatus = "stored-function-parameter-response-unavailable";
        return out;
    }
    const TMatrixDSym covariance = fitResult->GetCovarianceMatrix();
    if (covariance.GetNrows() != npar) {
        out.statStatus = "covariance-parameter-mismatch";
        return out;
    }
    std::vector<int> active;
    for (int i = 0; i < npar; ++i) {
        for (int j = 0; j < npar; ++j) {
            const double cov = covariance(i, j);
            if (!std::isfinite(cov) || (i == j && cov < 0.0)) {
                out.statStatus = "invalid-fit-covariance";
                return out;
            }
        }
        if (covariance(i, i) > 0.0) active.push_back(i);
    }
    if (active.empty()) { out.statStatus = "covariance-has-no-variance"; return out; }
    // Validate a correlation matrix so parameters with very different units
    // (e.g. BGBW normalization and temperature) cannot mask a negative mode.
    TMatrixDSym correlation(static_cast<int>(active.size()));
    for (int i = 0; i < npar; ++i) {
        if (covariance(i, i) == 0.0) {
            for (int j = 0; j < npar; ++j) {
                if (covariance(i, j) != 0.0) { out.statStatus = "invalid-fit-covariance"; return out; }
            }
        }
    }
    for (size_t i = 0; i < active.size(); ++i) {
        for (size_t j = 0; j < active.size(); ++j) {
            correlation(i, j) = covariance(active[i], active[j]) /
                std::sqrt(covariance(active[i], active[i]) * covariance(active[j], active[j]));
        }
    }
    const auto eigenvalues = TMatrixDSymEigen(correlation).GetEigenValues();
    for (int i = 0; i < eigenvalues.GetNrows(); ++i) {
        if (!std::isfinite(eigenvalues[i]) || eigenvalues[i] < -1e-10) {
            out.statStatus = "invalid-fit-covariance";
            return out;
        }
    }
    std::vector<double> gradient(static_cast<size_t>(npar), 0.0);
    for (int ip : active) {
        const double center = parameters[ip];
        const double step = 1e-4 * std::max({std::fabs(center), std::sqrt(covariance(ip, ip)), 1e-8});
        double plus = center + step;
        double minus = center - step;
        double lo = 0.0, hi = 0.0;
        spectrum->GetParLimits(ip, lo, hi);
        if (hi > lo) { plus = std::min(plus, hi); minus = std::max(minus, lo); }
        if (!(plus > minus)) { out.statStatus = "parameter-derivative-unavailable"; return out; }
        auto shifted = parameters;
        shifted[ip] = plus;
        const auto up = spectrum_moment_detail::Integrate(spectrum, shifted, ptMin, ptMax);
        shifted[ip] = minus;
        const auto down = spectrum_moment_detail::Integrate(spectrum, shifted, ptMin, ptMax);
        if (!up.valid || !down.valid) { out.statStatus = "parameter-derivative-unavailable"; return out; }
        gradient[ip] = (up.meanPt - down.meanPt) / (plus - minus);
        if (!std::isfinite(gradient[ip])) { out.statStatus = "nonfinite-parameter-derivative"; return out; }
    }
    double variance = 0.0;
    for (int i = 0; i < npar; ++i) {
        for (int j = 0; j < npar; ++j) variance += gradient[i] * covariance(i, j) * gradient[j];
    }
    if (!std::isfinite(variance) || variance < 0.0) { out.statStatus = "invalid-propagated-variance"; return out; }
    out.statError = std::sqrt(variance);
    out.statValid = true;
    out.statStatus = "fit-covariance";
    return out;
}

} // namespace UnifiedAnalysis
