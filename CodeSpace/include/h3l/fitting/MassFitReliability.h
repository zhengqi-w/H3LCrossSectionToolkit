#pragma once

#include "h3l/config/Json.h"
#include <RooAbsData.h>
#include <RooAbsPdf.h>
#include <RooAbsReal.h>
#include <RooArgSet.h>
#include <RooFitResult.h>
#include <RooRealVar.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace GeneralHelper {

// Numerical acceptance, not a prescription for a smaller statistical error.
// There are no loading-time actions or changes to global minimizer defaults.
struct MassFitNumericalPolicy {
    static constexpr double maxEdm = 1e-3;
    static constexpr double boundaryFraction = 1e-3;
    static constexpr double inwardFraction = 1e-2;
    static constexpr double nllDescentTolerance = 1e-4;
};

class MassFitNumericalError : public std::runtime_error {
public:
    explicit MassFitNumericalError(const std::string &message) : std::runtime_error(message) {}
};

struct ReliableMassFitResult {
    std::shared_ptr<RooFitResult> result;
    Json diagnostics;
};

namespace MassFitDetail {

inline Json Number(double value) {
    return std::isfinite(value) ? Json(value) : Json(nullptr);
}

struct ParameterState {
    RooRealVar *parameter;
    double value;
    double error;
    bool hasError;
};

inline std::vector<ParameterState> CaptureParameters(RooArgSet &parameters) {
    std::vector<ParameterState> state;
    for (auto *argument : parameters) {
        auto *parameter = dynamic_cast<RooRealVar *>(argument);
        if (parameter && !parameter->isConstant()) {
            state.push_back({parameter, parameter->getVal(), parameter->getError(), parameter->hasError()});
        }
    }
    return state;
}

inline void RestoreParameters(const std::vector<ParameterState> &state) {
    for (const auto &item : state) {
        item.parameter->setVal(item.value);
        if (item.hasError) item.parameter->setError(item.error);
        else item.parameter->removeError();
    }
}

inline void RestoreResult(RooArgSet &parameters, const RooFitResult &result) {
    for (auto *argument : result.floatParsFinal()) {
        const auto *saved = dynamic_cast<const RooRealVar *>(argument);
        auto *live = dynamic_cast<RooRealVar *>(parameters.find(argument->GetName()));
        if (saved && live) {
            live->setVal(saved->getVal());
            live->setError(saved->getError());
        }
    }
}

inline void InteriorRestart(const std::vector<ParameterState> &initial) {
    RestoreParameters(initial);
    for (const auto &item : initial) {
        auto &parameter = *item.parameter;
        const double low = parameter.getMin(), high = parameter.getMax();
        const double span = high - low;
        if (std::isfinite(low) && std::isfinite(high) && span > 0.0) {
            if (parameter.getVal() - low <= MassFitNumericalPolicy::boundaryFraction * span ||
                high - parameter.getVal() <= MassFitNumericalPolicy::boundaryFraction * span) {
                parameter.setVal(low + 0.5 * span);
            }
            parameter.setError(0.02 * span);
        } else {
            parameter.setError(std::max(1e-6, 0.05 * std::abs(parameter.getVal())));
        }
    }
}

inline Json DescribeResult(const RooFitResult *result) {
    Json out{{"status", result ? result->status() : -1},
             {"covariance_quality", result ? result->covQual() : -1}};
    if (!result) return out;
    out["edm"] = Number(result->edm());
    out["fit_min_nll"] = Number(result->minNll());
    out["invalid_nll_evaluations"] = result->numInvalidNLL();
    out["parameters"] = Json::array();
    for (auto *argument : result->floatParsFinal()) {
        const auto *parameter = dynamic_cast<const RooRealVar *>(argument);
        if (!parameter) continue;
        out["parameters"].push_back({{"name", parameter->GetName()},
            {"value", Number(parameter->getVal())}, {"error", Number(parameter->getError())},
            {"min", Number(parameter->getMin())}, {"max", Number(parameter->getMax())}});
    }
    out["status_history"] = Json::array();
    for (unsigned int index = 0; index < result->numStatusHistory(); ++index) {
        out["status_history"].push_back({{"label", result->statusLabelHistory(index)},
                                             {"code", result->statusCodeHistory(index)}});
    }
    const auto &covariance = result->covarianceMatrix();
    const auto correlation = result->correlationMatrix();
    out["covariance"] = Json::array();
    out["correlation"] = Json::array();
    for (int row = 0; row < covariance.GetNrows(); ++row) {
        Json covRow = Json::array(), corRow = Json::array();
        for (int column = 0; column < covariance.GetNcols(); ++column) {
            covRow.push_back(Number(covariance(row, column)));
            corRow.push_back(Number(correlation(row, column)));
        }
        out["covariance"].push_back(covRow);
        out["correlation"].push_back(corRow);
    }
    return out;
}

// A bound is not itself a rejection: a genuine constrained minimum is valid.
// Moving one bounded coordinate inward must not improve this same physical NLL.
inline Json BoundaryDescent(RooArgSet &parameters, RooAbsReal &nll, double nominal) {
    Json probes = Json::array();
    for (const auto &item : CaptureParameters(parameters)) {
        auto &parameter = *item.parameter;
        const double low = parameter.getMin(), high = parameter.getMax(), span = high - low;
        if (!std::isfinite(low) || !std::isfinite(high) || !(span > 0.0)) continue;
        double trial = item.value;
        std::string boundary;
        if (item.value - low <= MassFitNumericalPolicy::boundaryFraction * span) {
            trial = low + MassFitNumericalPolicy::inwardFraction * span;
            boundary = "lower";
        } else if (high - item.value <= MassFitNumericalPolicy::boundaryFraction * span) {
            trial = high - MassFitNumericalPolicy::inwardFraction * span;
            boundary = "upper";
        } else continue;
        parameter.setVal(trial);
        const double value = nll.getVal();
        parameter.setVal(item.value);
        probes.push_back({{"parameter", parameter.GetName()}, {"boundary", boundary},
                          {"value", Number(item.value)}, {"probe_value", Number(trial)},
                          {"delta_nll", Number(value - nominal)}});
    }
    return probes;
}

} // namespace MassFitDetail

// Attempt 0 is the original fit verbatim. Numerical recovery changes neither
// the PDF nor the likelihood/ranges/bounds, and never selects by smaller error.
inline ReliableMassFitResult RunReliableMassFit(
    RooAbsPdf &pdf, RooAbsData &data, const std::string &phase,
    const std::function<std::unique_ptr<RooFitResult>(bool)> &fit,
    const std::function<std::unique_ptr<RooAbsReal>()> &makeUnOffsetNll,
    bool seedOnly = false) {
    using namespace MassFitDetail;
    std::unique_ptr<RooArgSet> parameters{pdf.getParameters(data)};
    const auto initial = CaptureParameters(*parameters);
    Json diagnostics{{"phase", phase}, {"attempts", Json::array()}, {"selected_attempt", -1},
        {"policy", {{"max_edm", MassFitNumericalPolicy::maxEdm},
                    {"boundary_fraction", MassFitNumericalPolicy::boundaryFraction},
                    {"inward_fraction", MassFitNumericalPolicy::inwardFraction},
                    {"nll_descent_tolerance", MassFitNumericalPolicy::nllDescentTolerance}}}};
    std::unique_ptr<RooAbsReal> nll;
    std::shared_ptr<RooFitResult> best;
    double bestNll = std::numeric_limits<double>::infinity();
    double firstNll = std::numeric_limits<double>::quiet_NaN();
    for (int attempt = 0; attempt < 3; ++attempt) {
        if (attempt == 2) InteriorRestart(initial);
        auto result = fit(attempt != 0);
        if (!nll) nll = makeUnOffsetNll();
        if (result) RestoreResult(*parameters, *result);
        Json detail = DescribeResult(result.get());
        detail["attempt"] = attempt;
        detail["method"] = attempt == 0 ? "original" : attempt == 1 ? "offset_strategy2" : "interior_offset_strategy2";
        const double objective = nll ? nll->getVal() : std::numeric_limits<double>::quiet_NaN();
        if (attempt == 0) firstNll = objective;
        detail["common_unoffset_nll"] = Number(objective);
        Json reasons = Json::array();
        if (!result) reasons.push_back("missing_result");
        else {
            if (result->status() != 0) reasons.push_back("fit_status");
            if (result->covQual() != 3) reasons.push_back("covariance_quality");
            if (!std::isfinite(result->edm()) || result->edm() < 0.0 || result->edm() > MassFitNumericalPolicy::maxEdm)
                reasons.push_back("edm");
            if (!std::isfinite(result->minNll())) reasons.push_back("fit_nll");
            for (auto *argument : result->floatParsFinal()) {
                const auto *parameter = dynamic_cast<const RooRealVar *>(argument);
                if (!parameter || !std::isfinite(parameter->getVal()) ||
                    !std::isfinite(parameter->getError()) || !(parameter->getError() > 0.0)) {
                    reasons.push_back("parameter_or_error");
                    break;
                }
            }
        }
        if (!std::isfinite(objective)) reasons.push_back("common_nll");
        detail["boundary_probes"] = nll && std::isfinite(objective) ? BoundaryDescent(*parameters, *nll, objective) : Json::array();
        for (const auto &probe : detail["boundary_probes"]) {
            if (probe["delta_nll"].is_number() && probe["delta_nll"].get<double>() < -MassFitNumericalPolicy::nllDescentTolerance) {
                reasons.push_back("boundary_nll_descent");
                break;
            }
        }
        detail["reasons"] = reasons;
        detail["reliable"] = reasons.empty();
        diagnostics["attempts"].push_back(detail);
        if (reasons.empty() && objective < bestNll) {
            bestNll = objective;
            best = std::shared_ptr<RooFitResult>(std::move(result));
            diagnostics["selected_attempt"] = attempt;
        }
        if (attempt == 0 && best) break;
    }
    // A valid covariance at a demonstrably worse solution is not a recovery.
    if (best && std::isfinite(firstNll) && bestNll > firstNll + MassFitNumericalPolicy::nllDescentTolerance) {
        diagnostics["rejection"] = "recovered_nll_worse_than_original";
        best.reset();
    }
    diagnostics["reliable"] = bool(best);
    if (best) {
        RestoreResult(*parameters, *best);
        const auto &selected = diagnostics["attempts"][diagnostics["selected_attempt"].get<int>()];
        std::cout << "[Info] MassFitReliability: phase=" << phase
                  << " attempts=" << diagnostics["attempts"].size()
                  << " selected=" << diagnostics["selected_attempt"]
                  << " status=" << best->status() << " covQual=" << best->covQual()
                  << " edm=" << best->edm() << " original_reasons=" << diagnostics["attempts"][0]["reasons"]
                  << " common_nll=" << selected["common_unoffset_nll"] << '\n';
    } else {
        RestoreParameters(initial);
        diagnostics["selected_attempt"] = -1;
        if (!seedOnly) throw MassFitNumericalError("Unreliable mass fit: " + diagnostics.dump());
        diagnostics["seed_fallback"] = "original_background_initialization";
        std::cerr << "[Warn] MassFitReliability: seed-only prefit rejected; restore original background initialization: "
                  << diagnostics.dump() << '\n';
    }
    return {std::move(best), std::move(diagnostics)};
}

} // namespace GeneralHelper
