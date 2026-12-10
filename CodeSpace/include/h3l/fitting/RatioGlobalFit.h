#pragma once

#include <Fit/Fitter.h>
#include <TFitResult.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace UnifiedAnalysis {

struct RatioGlobalPoint {
    std::string label;
    double centralityLow{0.0};
    double centralityHigh{0.0};
    double ptLow{0.0};
    double ptHigh{0.0};
    double ratio{0.0};
    double statError{0.0};
};

struct RatioGlobalPol1Result {
    std::array<double, 2> parameters{{0.0, 0.0}};
    std::array<double, 4> covariance{{0.0, 0.0, 0.0, 0.0}};
    double chi2{std::numeric_limits<double>::quiet_NaN()};
    int ndf{0};
    int npoints{0};
    int status{-1};
    int covarianceStatus{-1};
    bool valid{false};
    std::shared_ptr<TFitResult> fitResult;

    double Evaluate(double centrality) const {
        return parameters[0] + parameters[1] * centrality;
    }
    double StatError(double centrality) const {
        return std::sqrt(std::max(0.0, covariance[0] +
            2.0 * centrality * covariance[1] + centrality * centrality * covariance[3]));
    }
};

inline double RatioGlobalBinAverage(const RatioGlobalPoint &point, const double *parameters) {
    // Exact integral / centrality-bin width for pol1, i.e. ROOT option I's
    // density convention. The pT interval labels independent observations;
    // neither its width nor its center reweights the chi2.
    return parameters[0] + parameters[1] * (0.5 * point.centralityLow + 0.5 * point.centralityHigh);
}

inline RatioGlobalPol1Result FitRatioGlobalPol1(
    const std::vector<RatioGlobalPoint> &points, const std::vector<double> &values = {}) {
    if (points.size() < 3 || (!values.empty() && values.size() != points.size()))
        throw std::invalid_argument("Ratio global pol1 requires at least three complete points and an exact-size override");
    std::set<std::string> labels;
    long double sw = 0.0L, sx = 0.0L, sy = 0.0L;
    for (size_t i = 0; i < points.size(); ++i) {
        const auto &point = points[i];
        const double y = values.empty() ? point.ratio : values[i];
        if (point.label.empty() || !labels.insert(point.label).second ||
            !std::isfinite(point.centralityLow) || !std::isfinite(point.centralityHigh) ||
            !(point.centralityHigh > point.centralityLow) ||
            !std::isfinite(point.ptLow) || !std::isfinite(point.ptHigh) || !(point.ptHigh > point.ptLow) ||
            !std::isfinite(point.ratio) || !(point.ratio > 0.0) ||
            !std::isfinite(point.statError) || !(point.statError > 0.0) ||
            !std::isfinite(y) || !(y > 0.0))
            throw std::invalid_argument("Ratio global pol1: invalid/duplicate/incomplete point " + point.label);
        const long double w = 1.0L / (static_cast<long double>(point.statError) * point.statError);
        const long double x = 0.5L * point.centralityLow + 0.5L * point.centralityHigh;
        sw += w;
        sx += w * x;
        sy += w * y;
    }
    const long double xbar = sx / sw;
    const long double ybar = sy / sw;
    long double sxx = 0.0L, sxy = 0.0L;
    for (size_t i = 0; i < points.size(); ++i) {
        const auto &point = points[i];
        const long double w = 1.0L / (static_cast<long double>(point.statError) * point.statError);
        const long double dx = 0.5L * point.centralityLow + 0.5L * point.centralityHigh - xbar;
        const long double y = values.empty() ? point.ratio : values[i];
        sxx += w * dx * dx;
        sxy += w * dx * (y - ybar);
    }
    if (!(sw > 0.0L) || !(sxx > 0.0L) || !std::isfinite(static_cast<double>(sw)) ||
        !std::isfinite(static_cast<double>(sxx)))
        throw std::invalid_argument("Ratio global pol1: centrality design is rank deficient");
    // Deterministic quadratic starting point. ROOT still minimizes the complete
    // objective and computes its covariance; errors are never chi2-rescaled.
    const double start[2] = {static_cast<double>(ybar - (sxy / sxx) * xbar),
                             static_cast<double>(sxy / sxx)};
    const double steps[2] = {std::sqrt(static_cast<double>(1.0L / sw + xbar * xbar / sxx)),
                             std::sqrt(static_cast<double>(1.0L / sxx))};
    auto objective = [&](const double *parameters) {
        long double chi2 = 0.0L;
        for (size_t i = 0; i < points.size(); ++i) {
            const double y = values.empty() ? points[i].ratio : values[i];
            const long double pull = (y - RatioGlobalBinAverage(points[i], parameters)) / points[i].statError;
            chi2 += pull * pull;
        }
        return static_cast<double>(chi2);
    };
    ROOT::Fit::Fitter fitter;
    fitter.Config().SetMinimizer("Minuit2", "Migrad");
    fitter.Config().MinimizerOptions().SetPrintLevel(0);
    fitter.Config().MinimizerOptions().SetTolerance(1e-8);
    fitter.Config().SetNormErrors(false);
    fitter.Config().SetParabErrors(true);
    fitter.Config().SetParamsSettings(2, start, steps);
    fitter.Config().ParSettings(0).SetName("a");
    fitter.Config().ParSettings(1).SetName("b");
    const bool fitted = fitter.FitFCN(2, objective, nullptr, static_cast<unsigned int>(points.size()), 1);
    RatioGlobalPol1Result result;
    result.fitResult = std::make_shared<TFitResult>(fitter.Result());
    result.npoints = static_cast<int>(points.size());
    result.ndf = result.npoints - 2;
    result.status = result.fitResult->Status();
    result.covarianceStatus = result.fitResult->CovMatrixStatus();
    if (result.fitResult->NPar() != 2) return result;
    for (int i = 0; i < 2; ++i) {
        result.parameters[i] = result.fitResult->Parameter(i);
        for (int j = 0; j < 2; ++j) result.covariance[2 * i + j] = result.fitResult->CovMatrix(i, j);
    }
    result.chi2 = objective(result.parameters.data());
    result.fitResult->SetChi2AndNdf(result.chi2, static_cast<unsigned int>(points.size()));
    result.valid = fitted && result.fitResult->IsValid() && result.status == 0 && result.covarianceStatus == 3 &&
                   std::isfinite(result.chi2) && result.chi2 >= 0.0;
    for (int i = 0; i < 2; ++i) {
        result.valid = result.valid && std::isfinite(result.parameters[i]) &&
                       std::isfinite(result.covariance[3 * i]) && result.covariance[3 * i] > 0.0;
        for (int j = 0; j < 2; ++j) result.valid = result.valid && std::isfinite(result.covariance[2 * i + j]);
    }
    return result;
}

using RatioGlobalVariationMap = std::map<std::string, double>;

inline std::vector<std::string> CoherentRatioVariationKeys(
    const std::vector<RatioGlobalVariationMap> &byPoint) {
    std::set<std::string> common;
    bool initialized = false;
    for (const auto &point : byPoint) {
        std::set<std::string> accepted;
        for (const auto &entry : point)
            if (std::isfinite(entry.second) && entry.second > 0.0) accepted.insert(entry.first);
        if (!initialized) {
            common = std::move(accepted);
            initialized = true;
        } else {
            for (auto it = common.begin(); it != common.end();) {
                if (!accepted.count(*it)) it = common.erase(it);
                else ++it;
            }
        }
    }
    return {common.begin(), common.end()};
}

inline std::vector<double> RatioVariationValues(
    const std::vector<RatioGlobalVariationMap> &byPoint, const std::string &key) {
    std::vector<double> values;
    values.reserve(byPoint.size());
    for (const auto &point : byPoint) {
        const auto value = point.find(key);
        if (value == point.end() || !std::isfinite(value->second) || !(value->second > 0.0))
            throw std::invalid_argument("Ratio global pol1: incomplete/invalid variation " + key);
        values.push_back(value->second);
    }
    return values;
}

// Active final ratio model: one shared constant fitted to every raw split point.
// The historical pol1 API above is retained for old-result compatibility only.
struct RatioGlobalPol0Result {
    double value{0.0}, variance{0.0}, statError{0.0};
    double chi2{std::numeric_limits<double>::quiet_NaN()};
    int ndf{0}, npoints{0}, status{-1}, covarianceStatus{-1};
    bool valid{false};
    std::shared_ptr<TFitResult> fitResult;
};

inline RatioGlobalPol0Result FitRatioGlobalPol0(
    const std::vector<RatioGlobalPoint> &points, const std::vector<double> &values = {}) {
    if (points.size() < 2 || (!values.empty() && values.size() != points.size()))
        throw std::invalid_argument("Ratio global pol0 requires at least two complete observations and an exact-size override");
    std::set<std::string> labels;
    long double sw = 0.0L, sy = 0.0L;
    for (size_t i = 0; i < points.size(); ++i) {
        const auto &point = points[i];
        const double y = values.empty() ? point.ratio : values[i];
        if (point.label.empty() || !labels.insert(point.label).second ||
            !std::isfinite(point.centralityLow) || !std::isfinite(point.centralityHigh) || !(point.centralityHigh > point.centralityLow) ||
            !std::isfinite(point.ptLow) || !std::isfinite(point.ptHigh) || !(point.ptHigh > point.ptLow) ||
            !std::isfinite(point.ratio) || !(point.ratio > 0.0) ||
            !std::isfinite(point.statError) || !(point.statError > 0.0) || !std::isfinite(y) || !(y > 0.0))
            throw std::invalid_argument("Ratio global pol0: invalid/duplicate/incomplete observation " + point.label);
        const long double w = 1.0L / (static_cast<long double>(point.statError) * point.statError);
        sw += w; sy += w * y;
    }
    if (!(sw > 0.0L) || !std::isfinite(static_cast<double>(sw)))
        throw std::invalid_argument("Ratio global pol0: invalid statistical weights");
    const double start[1] = {static_cast<double>(sy / sw)};
    const double steps[1] = {std::sqrt(static_cast<double>(1.0L / sw))};
    auto objective = [&](const double *parameters) {
        long double chi2 = 0.0L;
        for (size_t i = 0; i < points.size(); ++i) {
            const double y = values.empty() ? points[i].ratio : values[i];
            const long double pull = (y - parameters[0]) / points[i].statError;
            chi2 += pull * pull;
        }
        return static_cast<double>(chi2);
    };
    ROOT::Fit::Fitter fitter;
    fitter.Config().SetMinimizer("Minuit2", "Migrad");
    fitter.Config().MinimizerOptions().SetPrintLevel(0);
    fitter.Config().MinimizerOptions().SetTolerance(1e-8);
    fitter.Config().SetNormErrors(false); fitter.Config().SetParabErrors(true);
    fitter.Config().SetParamsSettings(1, start, steps); fitter.Config().ParSettings(0).SetName("R0");
    const bool fitted = fitter.FitFCN(1, objective, nullptr, static_cast<unsigned int>(points.size()), 1);
    RatioGlobalPol0Result result;
    result.fitResult = std::make_shared<TFitResult>(fitter.Result());
    result.npoints = static_cast<int>(points.size()); result.ndf = result.npoints - 1;
    result.status = result.fitResult->Status(); result.covarianceStatus = result.fitResult->CovMatrixStatus();
    if (result.fitResult->NPar() != 1) return result;
    result.value = result.fitResult->Parameter(0); result.variance = result.fitResult->CovMatrix(0, 0);
    result.statError = std::sqrt(result.variance); result.chi2 = objective(&result.value);
    result.fitResult->SetChi2AndNdf(result.chi2, static_cast<unsigned int>(points.size()));
    result.valid = fitted && result.fitResult->IsValid() && result.status == 0 && result.covarianceStatus == 3 &&
        std::isfinite(result.value) && result.value > 0.0 && std::isfinite(result.variance) && result.variance > 0.0 &&
        std::isfinite(result.statError) && result.statError > 0.0 && std::isfinite(result.chi2) && result.chi2 >= 0.0;
    return result;
}

} // namespace UnifiedAnalysis
