#pragma once

#include "h3l/fitting/MassFitReliability.h"
#include <RooFormulaVar.h>
#include <TNamed.h>
#include <functional>

// WP-private numerical policy. No global minimizer settings or load-time actions.
namespace WpFitReliability {
using Json = nlohmann::json;
constexpr double positiveMargin = 1e-10;

inline double ChebyMinimum(int order, double c0, double c1 = 0.0) {
    if (!std::isfinite(c0) || !std::isfinite(c1) || order < 1 || order > 2)
        return -std::numeric_limits<double>::infinity();
    if (order == 1) return 1.0 - std::abs(c0);
    double value = std::min(1.0 - c0 + c1, 1.0 + c0 + c1);
    if (c1 > 0.0) {
        const double vertex = -c0 / (4.0 * c1);
        if (vertex > -1.0 && vertex < 1.0)
            value = std::min(value, 1.0 - c1 - c0*c0/(8.0*c1));
    }
    return value;
}
inline bool ChebyPositive(int order, double c0, double c1 = 0.0) {
    return ChebyMinimum(order, c0, c1) > 0.0;
}
inline Json Background(int order, double c0, double c1) {
    return {{"order", order}, {"c0", GeneralHelper::MassFitDetail::Number(c0)},
            {"c1", GeneralHelper::MassFitDetail::Number(order == 2 ? c1 : 0.0)},
            {"minimum_over_full_mass_range", GeneralHelper::MassFitDetail::Number(ChebyMinimum(order, c0, c1))},
            {"positive_over_full_mass_range", ChebyPositive(order, c0, c1)}};
}

// This parameterization covers the full degree-1/2 Cheby domain with minimum
// >= margin. It does not replace the polynomial or clip its evaluated curve.
struct PositiveCheby {
    RooRealVar c1;
    RooRealVar u;
    RooFormulaVar c0;
    RooArgList coefficients;
    RooChebychev pdf;
    static std::string Formula(int order) {
        if (order == 1) return "@0*(1-1e-10)";
        return "@0*(@1<=(1-1e-10)/3 ? 1+@1-1e-10 : sqrt(8*@1*(1-1e-10-@1)))";
    }
    static double Bound(int order, double second) {
        if (order == 1) return 1.0-positiveMargin;
        const double s = 1.0-positiveMargin;
        return second <= s/3.0 ? s+second : std::sqrt(std::max(0.0, 8.0*second*(s-second)));
    }
    PositiveCheby(RooRealVar &mass, int order, double first, double second, const std::string &name)
      : c1((name+"_c1").c_str(), "positive Cheby c1",
            std::clamp(second, -0.9, 0.9), -1.0+positiveMargin, 1.0-positiveMargin),
        u((name+"_u").c_str(), "positive Cheby normalized c0", 0.0, -1.0, 1.0),
        c0((name+"_c0").c_str(), Formula(order).c_str(), order == 1 ? RooArgList(u) : RooArgList(u,c1)),
        coefficients(order == 1 ? RooArgList(c0) : RooArgList(c0,c1)),
        pdf((name+"_pdf").c_str(), "same-order globally positive Cheby", mass, coefficients) {
        const double bound = Bound(order, c1.getVal());
        u.setVal(bound > 0.0 && std::isfinite(first) ? std::clamp(first/bound, -0.9, 0.9) : 0.0);
        if (order == 1) c1.setConstant(true);
    }
};

struct Result {
    std::shared_ptr<RooFitResult> fit;
    Json diagnostics;
    bool reliable() const { return bool(fit); }
};

inline Result Fit(RooAbsPdf &pdf, RooAbsData &data, const std::string &phase,
                  const std::function<std::unique_ptr<RooFitResult>(bool)> &attempt,
                  const std::function<std::unique_ptr<RooAbsReal>()> &makeNll,
                  const std::function<Json()> &background = {}) {
    using namespace GeneralHelper::MassFitDetail;
    std::unique_ptr<RooArgSet> parameters{pdf.getParameters(data)};
    const auto initial = CaptureParameters(*parameters);
    Result out;
    out.diagnostics = {{"phase", phase}, {"attempts", Json::array()}, {"selected_attempt", -1},
        {"reliable", false}, {"max_edm", GeneralHelper::MassFitNumericalPolicy::maxEdm},
        {"tails_fixed_during_data_fit", phase != "wp_mc"}};
    std::vector<ParameterState> bestState;
    double bestNll = std::numeric_limits<double>::infinity();
    double firstPhysicalNll = std::numeric_limits<double>::quiet_NaN();
    for (int index = 0; index < 3; ++index) {
        if (index == 2) InteriorRestart(initial);
        std::unique_ptr<RooFitResult> result;
        std::string exception;
        try { result = attempt(index != 0); }
        catch (const std::exception &error) { exception = error.what(); }
        Json detail = DescribeResult(result.get());
        detail["attempt"] = index;
        detail["method"] = index == 0 ? "original" : index == 1 ? "positive_or_strategy2_recovery" : "interior_positive_recovery";
        if (!exception.empty()) detail["exception"] = exception;
        Json reasons = Json::array();
        if (!result) reasons.push_back("missing_result");
        else {
            if (result->status() != 0) reasons.push_back("fit_status");
            if (result->covQual() != 3) reasons.push_back("covariance_quality");
            if (!std::isfinite(result->edm()) || result->edm() < 0.0 || result->edm() > GeneralHelper::MassFitNumericalPolicy::maxEdm)
                reasons.push_back("edm");
            if (!std::isfinite(result->minNll())) reasons.push_back("fit_nll");
            const auto &covariance=result->covarianceMatrix();
            const auto correlation=result->correlationMatrix();
            bool finiteMatrices=true;
            for (int row=0; row<covariance.GetNrows(); ++row)
                for (int column=0; column<covariance.GetNcols(); ++column)
                    finiteMatrices = finiteMatrices && std::isfinite(covariance(row,column)) && std::isfinite(correlation(row,column));
            if (!finiteMatrices) reasons.push_back("nonfinite_covariance_or_correlation");
            for (auto *argument : result->floatParsFinal()) {
                auto *parameter = dynamic_cast<const RooRealVar *>(argument);
                if (!parameter || !std::isfinite(parameter->getVal()) || !std::isfinite(parameter->getError()) || !(parameter->getError() > 0.0)) {
                    reasons.push_back("parameter_or_error"); break;
                }
            }
        }
        const Json shape = background ? background() : Json::object();
        detail["background"] = shape;
        const bool positive = !background || shape.value("positive_over_full_mass_range", false);
        if (!positive) reasons.push_back("nonpositive_background");
        double objective = std::numeric_limits<double>::quiet_NaN();
        if (result && positive) {
            auto nll = makeNll();
            if (nll) objective = nll->getVal();
        }
        detail["common_unoffset_nll"] = Number(objective);
        if (index == 0 && positive) firstPhysicalNll = objective;
        if (!std::isfinite(objective)) reasons.push_back("common_nll");
        detail["reasons"] = reasons; detail["reliable"] = reasons.empty();
        out.diagnostics["attempts"].push_back(detail);
        if (reasons.empty() && objective < bestNll) {
            bestNll = objective;
            out.fit = std::shared_ptr<RooFitResult>(std::move(result));
            bestState = CaptureParameters(*parameters);
            out.diagnostics["selected_attempt"] = index;
        }
        if (index == 0 && out.fit) break; // Healthy legacy result remains exact.
    }
    if (out.fit && std::isfinite(firstPhysicalNll) && bestNll > firstPhysicalNll + GeneralHelper::MassFitNumericalPolicy::nllDescentTolerance) {
        out.diagnostics["rejection"] = "recovered_nll_worse_than_physical_original";
        out.fit.reset();
    }
    if (out.fit) RestoreParameters(bestState);
    else { RestoreParameters(initial); out.diagnostics["selected_attempt"] = -1; }
    out.diagnostics["reliable"] = out.reliable();
    return out;
}

inline void AddDiagnostics(RooPlot &frame, const Json &diagnostics) {
    for (int index=0; index<frame.numItems(); ++index) {
        auto *existing=frame.getObject(index);
        if (existing && std::string(existing->GetName())=="h3l_wp_fit_diagnostics") {
            frame.remove("h3l_wp_fit_diagnostics",true); break;
        }
    }
    auto *item = new TNamed("h3l_wp_fit_diagnostics", diagnostics.dump().c_str());
    frame.addObject(item);
}
inline void WriteDiagnostics(TDirectory *directory, const std::string &name, const Json &diagnostics) {
    if (!directory) return;
    TDirectory::TContext context(directory);
    TNamed item(name.c_str(), diagnostics.dump().c_str());
    item.Write(name.c_str(), TObject::kOverwrite);
}
} // namespace WpFitReliability
