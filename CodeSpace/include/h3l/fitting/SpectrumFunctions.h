#pragma once

#include "h3l/fitting/SpectrumParameters.h"

namespace UnifiedAnalysis {

inline int GetCanonicalNormIndex(const std::string &funcName) {
    if (IsBGBWFunction(funcName)) return 3;
    if (funcName == "fLevi") return 2;
    if (funcName == "fBoltzmann" || funcName == "fPtExp") return 1;
    if (funcName == "fTsallisBW") return 3;
    if (funcName == "fLogPolyPt" || funcName == "fLogPolyMt") return 0;
    return -1;
}

inline double ClampToSpectrumLimit(double value, const SpectrumParLimit &lim) {
    if (!(lim.second > lim.first)) return value;
    return std::min(lim.second, std::max(lim.first, value));
}

inline void SeedSpectrumNormFromHistogram(TH1D *h,
                                          TF1 *f,
                                          const std::string &funcName,
                                          const SpectrumFunctionConfig &cfg,
                                          double fitMin,
                                          double fitMax) {
    if (!h || !f) return;
    const int iCanonNorm = GetCanonicalNormIndex(funcName);
    const int iParNorm = GetCanonicalParameterIndex(funcName, iCanonNorm);
    if (iCanonNorm < 0 || iParNorm < 0 || iParNorm >= f->GetNpar()) return;

    const double oldNorm = f->GetParameter(iParNorm);
    const bool logNorm = (funcName == "fLogPolyPt" || funcName == "fLogPolyMt");
    f->SetParameter(iParNorm, logNorm ? 0.0 : 1.0);
    double num = 0.0;
    double den = 0.0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double x = h->GetXaxis()->GetBinCenter(ib);
        if (x < fitMin || x > fitMax) continue;
        const double y = h->GetBinContent(ib);
        const double e = h->GetBinError(ib);
        if (!std::isfinite(y) || y <= 0.0 || !std::isfinite(e) || e <= 0.0) continue;
        const double g = f->Eval(x);
        if (!std::isfinite(g) || g <= 0.0) continue;
        const double w = 1.0 / (e * e);
        num += y * g * w;
        den += g * g * w;
    }

    double seededNorm = (den > 0.0) ? (num / den) : oldNorm;
    if (logNorm) {
        seededNorm = (std::isfinite(seededNorm) && seededNorm > 0.0) ? std::log(seededNorm) : oldNorm;
    } else if (!std::isfinite(seededNorm) || seededNorm <= 0.0) {
        seededNorm = oldNorm;
    }
    if (static_cast<size_t>(iCanonNorm) < cfg.limits.size()) {
        seededNorm = ClampToSpectrumLimit(seededNorm, cfg.limits[static_cast<size_t>(iCanonNorm)]);
    }
    f->SetParameter(iParNorm, seededNorm);

    // The ARC reference uses an effectively unbounded positive BGBW norm. Passing
    // 1e-300--1e300 directly to Minuit makes its bounded-parameter transform
    // numerically singular, so represent the same physical range locally around
    // the data-driven seed while retaining the configured limits for QA/output.
    if (IsBGBWFunction(funcName) &&
        static_cast<size_t>(iCanonNorm) < cfg.limits.size() &&
        cfg.limits[static_cast<size_t>(iCanonNorm)].first <= 1e-250 &&
        cfg.limits[static_cast<size_t>(iCanonNorm)].second >= 1e250 &&
        std::isfinite(seededNorm) && seededNorm > 0.0) {
        constexpr double kNormWindowFactor = 1e6;
        const auto &configuredLimit = cfg.limits[static_cast<size_t>(iCanonNorm)];
        const double localMin = std::max(configuredLimit.first, seededNorm / kNormWindowFactor);
        const double localMax = std::min(configuredLimit.second, seededNorm * kNormWindowFactor);
        if (std::isfinite(localMin) && std::isfinite(localMax) && localMax > localMin) {
            f->SetParLimits(iParNorm, localMin, localMax);
        }
    }
}

inline std::vector<std::vector<double>> BuildSpectrumSeedGrid(const std::string &funcName,
                                                              const std::vector<double> &baseInit) {
    std::vector<std::vector<double>> seeds;
    if (!baseInit.empty()) seeds.push_back(baseInit);

    if (IsBGBWFunction(funcName)) {
        for (double beta : {0.45, 0.60, 0.72})
            for (double temp : {0.10, 0.16, 0.24, 0.34})
                for (double n : {0.5, 1.0, 2.5})
                    seeds.push_back({beta, temp, n, 1.0});
    } else if (funcName == "fLevi") {
        for (double temp : {0.06, 0.08, 0.09, 0.12, 0.18, 0.28, 0.45, 0.70, 1.00})
            for (double n : {2.1, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0, 80.0, 120.0, 150.0, 200.0, 300.0, 500.0})
                seeds.push_back({temp, n, 1.0});
    } else if (funcName == "fBoltzmann") {
        for (double temp : {0.06, 0.08, 0.10, 0.12, 0.18, 0.25, 0.35, 0.50, 0.80, 1.20})
            seeds.push_back({temp, 1.0});
    } else if (funcName == "fPtExp") {
        for (double temp : {0.03, 0.05, 0.07, 0.10, 0.14, 0.20, 0.35, 0.60, 0.90, 1.20, 1.80, 2.50})
            seeds.push_back({temp, 1.0});
    } else if (funcName == "fTsallisBW") {
        for (double beta : {0.35, 0.55, 0.70, 0.76, 0.82})
            for (double temp : {0.04, 0.08, 0.12, 0.16, 0.20, 0.28})
                for (double q : {1.0005, 1.002, 1.005, 1.010, 1.030, 1.080})
                    for (double ymax : {0.01, 0.03, 0.10, 0.50})
                        seeds.push_back({beta, temp, q, 1.0, ymax});
    } else if (funcName == "fLogPolyPt" || funcName == "fLogPolyMt") {
        for (double a1 : {-2.5, -1.8, -1.2, -0.8, -0.4, 0.0})
            for (double a2 : {-0.40, -0.20, -0.08, 0.0, 0.05})
                seeds.push_back({-12.0, a1, a2});
    }
    return seeds;
}

inline int CountPositiveSpectrumPoints(TH1D *h, double fitMin, double fitMax) {
    if (!h) return 0;
    int n = 0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double x = h->GetXaxis()->GetBinCenter(ib);
        if (x < fitMin || x > fitMax) continue;
        const double y = h->GetBinContent(ib);
        const double e = h->GetBinError(ib);
        if (std::isfinite(y) && y > 0.0 && std::isfinite(e) && e > 0.0) ++n;
    }
    return n;
}

inline void FixCanonicalSpectrumParameter(TF1 *f, const std::string &funcName, int iCanonical) {
    if (!f) return;
    const int ip = GetCanonicalParameterIndex(funcName, iCanonical);
    if (ip >= 0 && ip < f->GetNpar()) f->FixParameter(ip, f->GetParameter(ip));
}

inline bool IsParameterFixedByLimits(TF1 *f, int ip);

inline void StabilizeSparseSpectrumFit(TH1D *h,
                                       TF1 *f,
                                       const std::string &funcName,
                                       double fitMin,
                                       double fitMax) {
    const int nPoints = CountPositiveSpectrumPoints(h, fitMin, fitMax);
    if (nPoints <= 0 || !f) return;
    const int maxFree = std::max(1, nPoints - 1);
    const SpectrumFunctionConfig parCfg = ResolveSpectrumFunctionConfig(funcName, {});
    const int nCanonical = static_cast<int>(parCfg.initial.size());
    int nFree = 0;
    if (nCanonical > 0) {
        for (int iCanonical = 0; iCanonical < nCanonical; ++iCanonical) {
            const int ip = GetCanonicalParameterIndex(funcName, iCanonical);
            if (ip >= 0 && ip < f->GetNpar() && !IsParameterFixedByLimits(f, ip)) ++nFree;
        }
    } else {
        for (int ip = 0; ip < f->GetNpar(); ++ip) {
            if (!IsParameterFixedByLimits(f, ip)) ++nFree;
        }
    }
    if (nFree <= 0) return;

    auto fixAndCount = [&](int iCanonical) {
        if (nFree <= maxFree) return;
        const int ip = GetCanonicalParameterIndex(funcName, iCanonical);
        if (ip < 0 || ip >= f->GetNpar() || IsParameterFixedByLimits(f, ip)) return;
        FixCanonicalSpectrumParameter(f, funcName, iCanonical);
        --nFree;
    };

    if (IsBGBWFunction(funcName)) {
        // For very sparse peripheral spectra, keep the stable shape anchors and fit T/norm.
        fixAndCount(2); // n
        fixAndCount(0); // beta
        fixAndCount(1); // T, only if a single free parameter is required
    } else if (funcName == "fLevi") {
        fixAndCount(1); // n
        fixAndCount(0); // T, only if a single free parameter is required
    } else if (funcName == "fTsallisBW") {
        fixAndCount(4); // ymax
        fixAndCount(2); // q
        fixAndCount(0); // beta
        fixAndCount(1); // T, only if a single free parameter is required
    }
}

inline std::unique_ptr<TF1> BuildSpectrumFunction(const std::string &funcName,
                                                  const std::string &nameTag,
                                                  const std::map<std::string, SpectrumFunctionConfig> &configuredPars = {},
                                                  double mass = 2.991) {
    // BGBW from AliPWGFunc does not remain fit-equivalent after TF1::Clone()
    // in this ROOT setup, so keep the AliPWGFunc owner alive and fit the
    // original TF1 directly.
    static std::vector<AliPWGFunc *> sAliPwgOwners;
    auto *helper = new AliPWGFunc();
    sAliPwgOwners.push_back(helper);
    helper->SetVarType(AliPWGFunc::kdNdpt);

    const SpectrumFunctionConfig parCfg = ResolveSpectrumFunctionConfig(funcName, configuredPars);
    TF1 *raw = nullptr;
    if (IsBGBWFunction(funcName)) {
        raw = helper->GetBGBW(mass, 0.6, 0.2, 1.0, 500.0, ("fBGBW_" + nameTag).c_str());
    } else if (funcName == "fLevi") {
        raw = helper->GetLevi(mass, 0.45, 20.0, 1.0, ("fLevi_" + nameTag).c_str());
    } else if (funcName == "fBoltzmann") {
        raw = helper->GetBoltzmann(mass, 0.30, 1.0, ("fBoltzmann_" + nameTag).c_str());
    } else if (funcName == "fPtExp") {
        raw = helper->GetPTExp(0.35, 1.0, ("fPtExp_" + nameTag).c_str());
    } else if (funcName == "fTsallisBW") {
        raw = helper->GetTsallisBW(mass, 0.76, 0.16, 1.003, 1.0, 0.03,
                                   ("fTsallisBW_" + nameTag).c_str());
    } else if (funcName == "fLogPolyPt") {
        raw = new TF1(("fLogPolyPt_" + nameTag).c_str(),
                      [](double *x, double *p) {
                          const double pt = x[0];
                          if (pt <= 0.0) return 0.0;
                          const double expo = p[0] + p[1] * pt + p[2] * pt * pt;
                          return pt * std::exp(expo);
                      },
                      0.0,
                      10.0,
                      3);
        raw->SetParNames("a0", "a1", "a2");
    } else if (funcName == "fLogPolyMt") {
        raw = new TF1(("fLogPolyMt_" + nameTag).c_str(),
                      [mass](double *x, double *p) {
                          const double pt = x[0];
                          if (pt <= 0.0) return 0.0;
                          const double mtMinusM = std::sqrt(pt * pt + mass * mass) - mass;
                          const double expo = p[0] + p[1] * mtMinusM + p[2] * mtMinusM * mtMinusM;
                          return pt * std::exp(expo);
                      },
                      0.0,
                      10.0,
                      3);
        raw->SetParNames("a0", "a1", "a2");
    }

    if (!raw) {
        return nullptr;
    }
    if (funcName == "fTsallisBW" && raw->GetNpar() > 0) {
        raw->FixParameter(0, mass);
    }
    ApplySpectrumFunctionConfig(raw, funcName, parCfg);
    raw->SetRange(0.0, 10.0);
    raw->SetNpx(1200);
    raw->SetLineWidth(2);
    return std::unique_ptr<TF1>(raw);
}

inline bool FitHistogramWithFunction(TH1D *h,
                                     TF1 *f,
                                     double fitMin,
                                     double fitMax,
                                     TFitResultPtr *fitResultOut = nullptr,
                                     bool estimateParameterErrors = false) {
    if (!h || !f) return false;
    if (!(fitMax > fitMin)) return false;
    static std::mutex sFitMutex;
    const bool imtWasEnabled = ROOT::IsImplicitMTEnabled();
    const unsigned int imtThreads = ROOT::GetThreadPoolSize();
    if (imtWasEnabled) ROOT::DisableImplicitMT();

    int fitStatus = -1;
    TFitResultPtr fitRes;
    {
        std::lock_guard<std::mutex> lock(sFitMutex);
        // Corrected histograms store bin-averaged densities. Integrate the
        // model over each bin for every nominal, seed, retry and trial fit.
        fitRes = h->Fit(f, estimateParameterErrors ? "Q0RINSE" : "Q0RINS", "", fitMin, fitMax);
        fitStatus = static_cast<int>(fitRes);
    }

    if (imtWasEnabled) ROOT::EnableImplicitMT(imtThreads > 0 ? imtThreads : 1);
    if (fitResultOut) {
        *fitResultOut = fitRes;
    }
    if (fitStatus == 0) return true;

    const double probeX = 0.5 * (fitMin + fitMax);
    const double probeY = f->Eval(probeX);
    const double chi2 = f->GetChisquare();
    const int ndf = f->GetNDF();
    const double chi2Ndf = (ndf > 0 && std::isfinite(chi2)) ? chi2 / static_cast<double>(ndf)
                                                            : std::numeric_limits<double>::infinity();
    const bool hasUsableShape = ndf > 0 &&
                                std::isfinite(chi2) &&
                                std::isfinite(probeY) &&
                                probeY > 0.0;
    if (hasUsableShape) {
        const std::string fname = f->GetName();
        bool printWarning = fname.find("_trail_") == std::string::npos &&
                            fname.find("_seed") == std::string::npos;
        if (printWarning) {
            static std::mutex sWarnMutex;
            static std::set<std::string> sWarnedFunctions;
            std::lock_guard<std::mutex> lock(sWarnMutex);
            printWarning = sWarnedFunctions.insert(fname).second;
        }
        if (printWarning) {
            std::cout << "[Warn] FitHistogramWithFunction: accepting non-zero ROOT fit status "
                      << fitStatus << " for " << f->GetName()
                      << " because the fitted shape is finite (chi2/ndf="
                      << chi2Ndf << ", chi2=" << chi2 << ", ndf=" << ndf << ")" << std::endl;
        }
        return true;
    }
    return false;
}

inline std::unique_ptr<TF1> FitSpectrumFunctionBestSeed(
    TH1D *h,
    const std::string &funcName,
    const std::string &tag,
    const std::map<std::string, SpectrumFunctionConfig> &configuredPars,
    double fitMin,
    double fitMax,
    TFitResultPtr *fitResultOut = nullptr,
    bool estimateParameterErrors = false,
    const IntegralYieldConfig *lowPtGuardCfg = nullptr) {
    const SpectrumFunctionConfig baseCfg = ResolveSpectrumFunctionConfig(funcName, configuredPars);
    std::unique_ptr<TF1> bestFunc;
    TFitResultPtr bestFitRes;
    double bestScore = std::numeric_limits<double>::infinity();
    bool bestPassesLowPtGuard = false;
    int iSeed = 0;

    for (const auto &seed : BuildSpectrumSeedGrid(funcName, baseCfg.initial)) {
        SpectrumFunctionConfig seedCfg = baseCfg;
        seedCfg.initial = seed;
        for (size_t i = 0; i < seedCfg.initial.size() && i < seedCfg.limits.size(); ++i) {
            seedCfg.initial[i] = ClampToSpectrumLimit(seedCfg.initial[i], seedCfg.limits[i]);
        }
        for (size_t i = 0; i < seedCfg.fixed.size() && i < baseCfg.initial.size(); ++i) {
            if (seedCfg.fixed[i]) {
                if (i >= seedCfg.initial.size()) seedCfg.initial.resize(i + 1, 0.0);
                seedCfg.initial[i] = baseCfg.initial[i];
            }
        }
        std::map<std::string, SpectrumFunctionConfig> seedMap;
        seedMap[funcName] = seedCfg;
        auto f = BuildSpectrumFunction(funcName, tag + Form("_seed%d", iSeed), seedMap);
        ++iSeed;
        if (!f) continue;
        SeedSpectrumNormFromHistogram(h, f.get(), funcName, seedCfg, fitMin, fitMax);
        StabilizeSparseSpectrumFit(h, f.get(), funcName, fitMin, fitMax);

        TFitResultPtr fitRes;
        if (!FitHistogramWithFunction(h, f.get(), fitMin, fitMax, &fitRes, estimateParameterErrors)) continue;
        const double score = ComputeChi2Ndf(f.get());
        const int status = static_cast<int>(fitRes);
        const bool passesLowPtGuard = !lowPtGuardCfg || PassLowPtExtrapolationGuard(h, f.get(), *lowPtGuardCfg);
        const double rankedScore = score * (status == 0 ? 1.0 : 1.05);
        const bool improvesGuardClass = passesLowPtGuard && !bestPassesLowPtGuard;
        const bool sameGuardClassBetter = passesLowPtGuard == bestPassesLowPtGuard && rankedScore < bestScore;
        if (std::isfinite(rankedScore) && (improvesGuardClass || sameGuardClassBetter)) {
            bestScore = rankedScore;
            bestPassesLowPtGuard = passesLowPtGuard;
            bestFitRes = fitRes;
            bestFunc = std::move(f);
        }
    }

    if (fitResultOut) *fitResultOut = bestFitRes;
    return bestFunc;
}

inline double IntegrateFunction(TF1 *f, double xMin, double xMax) {
    if (!f || !(xMax > xMin)) return 0.0;
    constexpr int nSteps = 2000;
    const double h = (xMax - xMin) / static_cast<double>(nSteps);
    double sum = 0.0;
    for (int i = 0; i <= nSteps; ++i) {
        const double x = xMin + h * static_cast<double>(i);
        const double y = f->Eval(x);
        if (!std::isfinite(y)) return std::numeric_limits<double>::quiet_NaN();
        const double w = (i == 0 || i == nSteps) ? 1.0 : ((i % 2 == 0) ? 2.0 : 4.0);
        sum += w * y;
    }
    return sum * h / 3.0;
}

inline double ExtractAbsorptionMultiplier(const std::string &label) {
    const size_t xpos = label.find('x');
    const size_t start = (xpos == std::string::npos) ? 0 : xpos + 1;
    for (size_t i = start; i < label.size(); ++i) {
        if (!(std::isdigit(static_cast<unsigned char>(label[i])) || label[i] == '.' || label[i] == '+' || label[i] == '-')) continue;
        size_t j = i + 1;
        while (j < label.size() &&
               (std::isdigit(static_cast<unsigned char>(label[j])) || label[j] == '.' || label[j] == 'e' || label[j] == 'E' ||
                label[j] == '+' || label[j] == '-')) {
            ++j;
        }
        try {
            return std::stod(label.substr(i, j - i));
        } catch (...) {
            return std::numeric_limits<double>::infinity();
        }
    }
    return std::numeric_limits<double>::infinity();
}

inline void SeedFitParametersFromReference(TF1 *target, TF1 *reference) {
    if (!target || !reference) return;
    const int n = std::min(target->GetNpar(), reference->GetNpar());
    for (int ip = 0; ip < n; ++ip) {
        target->SetParameter(ip, reference->GetParameter(ip));
    }
}

inline bool IsWithinActiveParLimits(TF1 *f, int ip, double value) {
    if (!f || ip < 0 || ip >= f->GetNpar()) return false;
    double lo = 0.0;
    double hi = 0.0;
    f->GetParLimits(ip, lo, hi);
    if (!(hi > lo)) return true;
    return value >= lo && value <= hi;
}

inline bool IsNearActiveParLimit(TF1 *f, int ip) {
    if (!f || ip < 0 || ip >= f->GetNpar()) return false;
    double lo = 0.0;
    double hi = 0.0;
    f->GetParLimits(ip, lo, hi);
    if (!(hi > lo)) return false;
    const double value = f->GetParameter(ip);
    const double tol = std::max(1e-9, 1e-3 * (hi - lo));
    return std::abs(value - lo) < tol || std::abs(value - hi) < tol;
}

inline bool IsParameterFixedByLimits(TF1 *f, int ip) {
    if (!f || ip < 0 || ip >= f->GetNpar()) return false;
    double lo = 0.0;
    double hi = 0.0;
    f->GetParLimits(ip, lo, hi);
    return lo == hi && lo != 0.0;
}

inline double ParameterFallbackSigma(TF1 *f, int ip) {
    if (!f || ip < 0 || ip >= f->GetNpar()) return 0.0;
    if (IsNearActiveParLimit(f, ip)) return 0.0;
    double lo = 0.0;
    double hi = 0.0;
    f->GetParLimits(ip, lo, hi);
    const double value = std::abs(f->GetParameter(ip));
    double sigma = (value > 0.0) ? 0.05 * value : 0.0;
    if (hi > lo) {
        const double spanSigma = 0.005 * (hi - lo);
        if (!(sigma > 0.0)) sigma = spanSigma;
        sigma = std::min(sigma, 0.02 * (hi - lo));
    }
    return (std::isfinite(sigma) && sigma > 0.0) ? sigma : 0.0;
}

} // namespace UnifiedAnalysis
