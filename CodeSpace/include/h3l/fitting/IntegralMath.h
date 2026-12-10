#pragma once

#include "h3l/analysis/IntegralTypes.h"
#include "h3l/fitting/GaussianUncertainty.h"

namespace UnifiedAnalysis {

inline double IntegrateFunction(TF1 *f, double xMin, double xMax);

inline double ComputeHistogramIntegral(TH1D *h) {
    if (!h) return 0.0;
    double sum = 0.0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        sum += h->GetBinContent(ib) * h->GetXaxis()->GetBinWidth(ib);
    }
    return sum;
}

inline bool GetMeasuredRange(TH1D *h,
                             const std::vector<double> *measuredEdges,
                             double &measuredMin,
                             double &measuredMax) {
    if (measuredEdges && measuredEdges->size() >= 2) {
        measuredMin = measuredEdges->front();
        measuredMax = measuredEdges->back();
        return std::isfinite(measuredMin) && std::isfinite(measuredMax) && measuredMax > measuredMin;
    }
    if (!h || h->GetNbinsX() <= 0) return false;
    measuredMin = h->GetXaxis()->GetBinLowEdge(1);
    measuredMax = h->GetXaxis()->GetBinUpEdge(h->GetNbinsX());
    return std::isfinite(measuredMin) && std::isfinite(measuredMax) && measuredMax > measuredMin;
}

inline std::vector<std::pair<double, double>> BuildExtrapolationRanges(TH1D *h,
                                                                       const IntegralYieldConfig &cfg,
                                                                       const std::vector<double> *measuredEdges = nullptr) {
    std::vector<std::pair<double, double>> ranges;
    double measuredMin = 0.0;
    double measuredMax = 0.0;
    if (!GetMeasuredRange(h, measuredEdges, measuredMin, measuredMax)) return ranges;
    if (measuredMin > cfg.integrateMin) {
        ranges.emplace_back(cfg.integrateMin, measuredMin);
    }
    if (cfg.integrateMax > measuredMax) {
        ranges.emplace_back(measuredMax, cfg.integrateMax);
    }
    return ranges;
}

inline double ComputeHybridIntegral(TH1D *h,
                                    TF1 *f,
                                    const IntegralYieldConfig &cfg,
                                    const std::vector<double> *measuredEdges = nullptr) {
    double sum = ComputeHistogramIntegral(h);
    if (!f) return sum;
    for (const auto &range : BuildExtrapolationRanges(h, cfg, measuredEdges)) {
        if (range.second > range.first) {
            sum += IntegrateFunction(f, range.first, range.second);
        }
    }
    return sum;
}

inline std::string BuildIntegralDecayString(const std::string &isMatter) {
    if (isMatter == "matter") {
        return "{}^{3}_{#Lambda}H #rightarrow ^{3}He+#pi^{-}";
    }
    if (isMatter == "antimatter") {
        return "{}^{3}_{#bar{#Lambda}}#bar{H} #rightarrow ^{3}#bar{He}+#pi^{+}";
    }
    if (isMatter == "both") {
        return "{}^{3}_{#Lambda}H + {}^{3}_{#bar{#Lambda}}#bar{H} #rightarrow ^{3}He + #pi^{-} (^{3}#bar{He} + #pi^{+})";
    }
    return std::string();
}

inline double ComputeHistogramIntegralError(TH1D *h) {
    if (!h) return 0.0;
    double err2 = 0.0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double e = h->GetBinError(ib) * h->GetXaxis()->GetBinWidth(ib);
        err2 += e * e;
    }
    return std::sqrt(std::max(0.0, err2));
}

inline double ComputeChi2Ndf(TF1 *f) {
    if (!f || f->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    return f->GetChisquare() / static_cast<double>(f->GetNDF());
}

inline std::pair<double, double> ComputeRobustDisplayRange(const std::vector<double> &values,
                                                           double fallbackCenter,
                                                           double fallbackWidth,
                                                           double lowQuantile = 0.01,
                                                           double highQuantile = 0.99) {
    std::vector<double> finite;
    finite.reserve(values.size());
    for (double v : values) {
        if (std::isfinite(v)) finite.push_back(v);
    }
    if (finite.empty()) {
        const double width = std::max(std::abs(fallbackWidth), 1e-12);
        return {fallbackCenter - width, fallbackCenter + width};
    }
    std::sort(finite.begin(), finite.end());
    auto pickQuantile = [&](double q) {
        q = std::clamp(q, 0.0, 1.0);
        const double pos = q * static_cast<double>(finite.size() - 1);
        const size_t lo = static_cast<size_t>(std::floor(pos));
        const size_t hi = std::min(finite.size() - 1, lo + 1);
        const double frac = pos - static_cast<double>(lo);
        return finite[lo] * (1.0 - frac) + finite[hi] * frac;
    };
    double rMin = pickQuantile(lowQuantile);
    double rMax = pickQuantile(highQuantile);
    if (!(rMax > rMin)) {
        rMin = finite.front();
        rMax = finite.back();
    }
    if (!(rMax > rMin)) {
        const double width = std::max({std::abs(fallbackWidth), 0.02 * std::abs(fallbackCenter), 1e-12});
        rMin = fallbackCenter - width;
        rMax = fallbackCenter + width;
    } else {
        const double pad = 0.10 * (rMax - rMin);
        rMin -= pad;
        rMax += pad;
    }
    return {rMin, rMax};
}

inline std::pair<double, double> ComputeMeanRms(const std::vector<double> &values) {
    double sum = 0.0;
    int n = 0;
    for (double v : values) {
        if (!std::isfinite(v)) continue;
        sum += v;
        ++n;
    }
    if (n <= 0) return {0.0, 0.0};
    const double mean = sum / static_cast<double>(n);
    double var = 0.0;
    for (double v : values) {
        if (!std::isfinite(v)) continue;
        const double d = v - mean;
        var += d * d;
    }
    return {mean, std::sqrt(std::max(0.0, var / static_cast<double>(n)))};
}

inline double ComputeQuantileHalfWidth(const std::vector<double> &values,
                                       double lowQuantile = 0.16,
                                       double highQuantile = 0.84) {
    std::vector<double> finite;
    finite.reserve(values.size());
    for (double v : values) {
        if (std::isfinite(v)) finite.push_back(v);
    }
    if (finite.size() < 2) return 0.0;
    std::sort(finite.begin(), finite.end());
    auto pickQuantile = [&](double q) {
        q = std::clamp(q, 0.0, 1.0);
        const double pos = q * static_cast<double>(finite.size() - 1);
        const size_t lo = static_cast<size_t>(std::floor(pos));
        const size_t hi = std::min(finite.size() - 1, lo + 1);
        const double frac = pos - static_cast<double>(lo);
        return finite[lo] * (1.0 - frac) + finite[hi] * frac;
    };
    const double lo = pickQuantile(lowQuantile);
    const double hi = pickQuantile(highQuantile);
    const double halfWidth = 0.5 * (hi - lo);
    return (std::isfinite(halfWidth) && halfWidth > 0.0) ? halfWidth : 0.0;
}

inline bool PassLowPtExtrapolationGuard(TH1D *h,
                                        TF1 *f,
                                        const IntegralYieldConfig &cfg,
                                        double *maxLowPtOut = nullptr,
                                        double *refOut = nullptr) {
    if (maxLowPtOut) *maxLowPtOut = std::numeric_limits<double>::quiet_NaN();
    if (refOut) *refOut = std::numeric_limits<double>::quiet_NaN();
    if (!h || !f || !(cfg.lowPtMaxFactor > 0.0)) return true;
    if (h->GetNbinsX() <= 0) return true;

    const double measuredMin = h->GetXaxis()->GetBinLowEdge(1);
    if (!(measuredMin > cfg.integrateMin)) return true;

    double ref = std::numeric_limits<double>::quiet_NaN();
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double y = h->GetBinContent(ib);
        const double e = h->GetBinError(ib);
        if (std::isfinite(y) && y > 0.0) {
            ref = y + (std::isfinite(e) && e > 0.0 ? 3.0 * e : 0.0);
            break;
        }
    }
    if (!(std::isfinite(ref) && ref > 0.0)) return true;

    double maxLowPt = 0.0;
    constexpr int nProbe = 80;
    for (int i = 0; i <= nProbe; ++i) {
        const double x = cfg.integrateMin + (measuredMin - cfg.integrateMin) *
                                             static_cast<double>(i) / static_cast<double>(nProbe);
        const double y = f->Eval(x);
        if (!std::isfinite(y) || y < 0.0) {
            if (maxLowPtOut) *maxLowPtOut = y;
            if (refOut) *refOut = ref;
            return false;
        }
        maxLowPt = std::max(maxLowPt, y);
    }
    if (maxLowPtOut) *maxLowPtOut = maxLowPt;
    if (refOut) *refOut = ref;
    return maxLowPt <= cfg.lowPtMaxFactor * ref;
}

inline double ComputeSpectrumChi2Ndf(TH1D *h, TF1 *f, double fitMin, double fitMax) {
    if (!h || !f) return std::numeric_limits<double>::infinity();
    double chi2 = 0.0;
    int nPoints = 0;
    int nFree = 0;
    for (int ip = 0; ip < f->GetNpar(); ++ip) {
        double lo = 0.0;
        double hi = 0.0;
        f->GetParLimits(ip, lo, hi);
        const bool fixed = (lo == hi && lo != 0.0);
        if (!fixed) ++nFree;
    }
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double x = h->GetXaxis()->GetBinCenter(ib);
        if (x < fitMin || x > fitMax) continue;
        const double y = h->GetBinContent(ib);
        const double e = h->GetBinError(ib);
        if (!std::isfinite(y) || !std::isfinite(e) || e <= 0.0) continue;
        const double yf = f->Eval(x);
        if (!std::isfinite(yf)) return std::numeric_limits<double>::infinity();
        const double pull = (y - yf) / e;
        chi2 += pull * pull;
        ++nPoints;
    }
    const int ndf = nPoints - nFree;
    if (ndf <= 0) return std::isfinite(chi2) ? chi2 : std::numeric_limits<double>::infinity();
    return chi2 / static_cast<double>(ndf);
}

inline bool AcceptGaussianFit(const TFitResultPtr &fitRes,
                              TF1 *f,
                              const TH1 *histogram,
                              double maxChi2Ndf,
                              GaussianUncertaintyDecision *decision = nullptr) {
    const auto quality = EvaluateGaussianUncertainty(fitRes, f, histogram, maxChi2Ndf);
    if (decision) *decision = quality;
    return quality.accepted;
}

inline double IntegrateFunction(TF1 *f, double xMin, double xMax);

inline double IntegrateFunctionRanges(TF1 *f,
                                      const std::vector<std::pair<double, double>> &ranges) {
    if (!f) return 0.0;
    double sum = 0.0;
    for (const auto &range : ranges) {
        if (range.second > range.first) sum += IntegrateFunction(f, range.first, range.second);
    }
    return sum;
}

inline double ComputeExtrapolatedIntegral(TF1 *f,
                                          TH1D *h,
                                          const IntegralYieldConfig &cfg,
                                          const std::vector<double> *measuredEdges = nullptr) {
    if (!f) return 0.0;
    return IntegrateFunctionRanges(f, BuildExtrapolationRanges(h, cfg, measuredEdges));
}

inline bool IsFitShapeFiniteOnRanges(TF1 *f,
                                     const std::vector<std::pair<double, double>> &ranges) {
    if (!f) return false;
    for (const auto &range : ranges) {
        if (!(range.second > range.first)) continue;
        const double integral = IntegrateFunction(f, range.first, range.second);
        if (!std::isfinite(integral)) return false;
        for (int i = 0; i <= 8; ++i) {
            const double x = range.first + (range.second - range.first) * static_cast<double>(i) / 8.0;
            const double y = f->Eval(x);
            if (!std::isfinite(y)) return false;
        }
    }
    return true;
}

inline bool HasUsableFitCovariance(TF1 *f,
                                   const TFitResultPtr &fitResult,
                                   const std::vector<std::pair<double, double>> &ranges) {
    if (!f || !fitResult.Get() || ranges.empty()) return false;
    if (!IsFitShapeFiniteOnRanges(f, ranges)) return false;
    const int npar = f->GetNpar();
    if (npar <= 0) return false;

    bool hasPositiveVariance = false;
    for (int ip = 0; ip < npar; ++ip) {
        for (int jp = 0; jp < npar; ++jp) {
            const double cov = fitResult->CovMatrix(ip, jp);
            if (!std::isfinite(cov)) return false;
            if (ip == jp) {
                if (cov < -1e-24) return false;
                if (cov > 0.0 && f->GetParError(ip) > 0.0) hasPositiveVariance = true;
            }
        }
    }
    return hasPositiveVariance;
}

inline double ComputeFitIntegralErrorFromCovariance(TF1 *f,
                                                    const TFitResultPtr &fitResult,
                                                    const std::vector<std::pair<double, double>> &ranges) {
    if (!f || !fitResult.Get()) return 0.0;
    if (ranges.empty()) return 0.0;
    if (!HasUsableFitCovariance(f, fitResult, ranges)) return 0.0;
    const int npar = f->GetNpar();
    if (npar <= 0) return 0.0;

    std::vector<double> original(static_cast<size_t>(npar), 0.0);
    std::vector<double> gradient(static_cast<size_t>(npar), 0.0);
    for (int ip = 0; ip < npar; ++ip) original[static_cast<size_t>(ip)] = f->GetParameter(ip);

    for (int ip = 0; ip < npar; ++ip) {
        const double err = f->GetParError(ip);
        const double step = std::max(std::abs(err), std::max(1e-6 * std::abs(original[static_cast<size_t>(ip)]), 1e-12));
        if (!std::isfinite(step) || step <= 0.0) continue;
        double lo = 0.0;
        double hi = 0.0;
        f->GetParLimits(ip, lo, hi);
        const bool hasLimits = hi > lo;
        const double center = original[static_cast<size_t>(ip)];
        double plusValue = center + step;
        double minusValue = center - step;
        if (hasLimits) {
            plusValue = std::min(hi, plusValue);
            minusValue = std::max(lo, minusValue);
        }

        if (!(plusValue > center) && !(minusValue < center)) continue;

        f->SetParameter(ip, plusValue);
        const double plus = IntegrateFunctionRanges(f, ranges);
        f->SetParameter(ip, minusValue);
        const double minus = IntegrateFunctionRanges(f, ranges);
        f->SetParameter(ip, center);
        if (std::isfinite(plus) && std::isfinite(minus) && plusValue > minusValue) {
            gradient[static_cast<size_t>(ip)] = (plus - minus) / (plusValue - minusValue);
        }
    }

    double err2 = 0.0;
    for (int ip = 0; ip < npar; ++ip) {
        for (int jp = 0; jp < npar; ++jp) {
            const double cov = fitResult->CovMatrix(ip, jp);
            if (!std::isfinite(cov)) continue;
            err2 += gradient[static_cast<size_t>(ip)] * cov * gradient[static_cast<size_t>(jp)];
        }
    }
    for (int ip = 0; ip < npar; ++ip) f->SetParameter(ip, original[static_cast<size_t>(ip)]);
    return std::sqrt(std::max(0.0, err2));
}

} // namespace UnifiedAnalysis
