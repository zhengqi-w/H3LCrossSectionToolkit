#pragma once

#include "h3l/fitting/IntegralMath.h"

namespace UnifiedAnalysis {

inline bool IsBGBWFunction(const std::string &funcName) {
    return funcName.rfind("fBGBW", 0) == 0;
}

inline SpectrumFunctionConfig DefaultSpectrumFunctionConfig(const std::string &funcName) {
    if (IsBGBWFunction(funcName)) {
        return SpectrumFunctionConfig{{0.6, 0.2, 1.0, 500.0},
                                      {{0.2, 0.9}, {0.05, 0.6}, {0.01, 5.0}, {1e-300, 1e300}}};
    }
    if (funcName == "fLevi") {
        return SpectrumFunctionConfig{{0.45, 20.0, 1.0},
                                      {{0.03, 2.0}, {2.0, 1e3}, {1e-9, 0.1}}};
    }
    if (funcName == "fBoltzmann") {
        return SpectrumFunctionConfig{{0.30, 1.0},
                                      {{0.03, 2.0}, {1e-9, 0.1}}};
    }
    if (funcName == "fPtExp") {
        return SpectrumFunctionConfig{{1.2, 1.0},
                                      {{0.03, 2.0}, {1e-9, 0.1}}};
    }
    if (funcName == "fTsallisBW") {
        return SpectrumFunctionConfig{{0.76, 0.16, 1.003, 1.0, 0.03},
                                      {{0.0, 0.95}, {0.005, 0.6}, {1.000001, 1.3}, {1e-10, 1e12}, {0.001, 2.0}}};
    }
    if (funcName == "fLogPolyPt" || funcName == "fLogPolyMt") {
        return SpectrumFunctionConfig{{-12.0, -1.0, 0.0},
                                      {{-50.0, 10.0}, {-20.0, 10.0}, {-10.0, 5.0}}};
    }
    return SpectrumFunctionConfig{};
}

inline SpectrumFunctionConfig ResolveSpectrumFunctionConfig(
    const std::string &funcName,
    const std::map<std::string, SpectrumFunctionConfig> &configured) {
    SpectrumFunctionConfig out = DefaultSpectrumFunctionConfig(funcName);
    auto it = configured.find(funcName);
    if (it == configured.end()) return out;
    if (!it->second.initial.empty()) out.initial = it->second.initial;
    if (!it->second.limits.empty()) out.limits = it->second.limits;
    if (!it->second.fixed.empty()) out.fixed = it->second.fixed;
    return out;
}

inline std::string NormalizeCentralityConfigKey(std::string key) {
    if (key.rfind("cen_", 0) == 0) key.erase(0, 4);
    std::replace(key.begin(), key.end(), '-', '_');
    key.erase(std::remove_if(key.begin(), key.end(), [](unsigned char c) {
                  return std::isspace(c) != 0 || c == '%';
              }),
              key.end());
    return key;
}

inline std::string FormatCentralityConfigKey(double cenMin, double cenMax) {
    auto fmt = [](double v) {
        std::ostringstream os;
        os << std::setprecision(12) << std::defaultfloat << v;
        std::string s = os.str();
        if (s.find('.') != std::string::npos) {
            while (!s.empty() && s.back() == '0') s.pop_back();
            if (!s.empty() && s.back() == '.') s.pop_back();
        }
        return s;
    };
    return fmt(cenMin) + "_" + fmt(cenMax);
}

inline bool IsFitFixEnabledForCentrality(const IntegralYieldConfig &cfg,
                                         double cenMin,
                                         double cenMax) {
    const std::string target = NormalizeCentralityConfigKey(FormatCentralityConfigKey(cenMin, cenMax));
    for (const auto &kv : cfg.fitFixByCentrality) {
        if (NormalizeCentralityConfigKey(kv.first) == target) return kv.second;
    }
    return false;
}

inline std::map<std::string, SpectrumFunctionConfig> ResolveCentralityFitFunctionParameters(
    const IntegralYieldConfig &cfg,
    double cenMin,
    double cenMax) {
    std::map<std::string, SpectrumFunctionConfig> out = cfg.fitFuncParameters;
    const std::string target = NormalizeCentralityConfigKey(FormatCentralityConfigKey(cenMin, cenMax));
    for (const auto &centKv : cfg.fitFuncParametersByCentrality) {
        if (NormalizeCentralityConfigKey(centKv.first) != target) continue;
        for (const auto &funcKv : centKv.second) out[funcKv.first] = funcKv.second;
        break;
    }
    if (!IsFitFixEnabledForCentrality(cfg, cenMin, cenMax)) {
        for (auto &kv : out) kv.second.fixed.clear();
    }
    return out;
}

inline std::vector<std::string> ResolveCentralityFitFunctionCandidates(
    const IntegralYieldConfig &cfg,
    double cenMin,
    double cenMax) {
    const std::string target = NormalizeCentralityConfigKey(FormatCentralityConfigKey(cenMin, cenMax));
    for (const auto &kv : cfg.fitFuncCandidatesByCentrality) {
        if (NormalizeCentralityConfigKey(kv.first) == target && !kv.second.empty()) return kv.second;
    }
    return cfg.fitFuncCandidates;
}

inline std::string ResolveCentralityNominalFitFunction(
    const IntegralYieldConfig &cfg,
    double cenMin,
    double cenMax) {
    const std::string target = NormalizeCentralityConfigKey(FormatCentralityConfigKey(cenMin, cenMax));
    for (const auto &kv : cfg.nominalFitFuncByCentrality) {
        if (NormalizeCentralityConfigKey(kv.first) == target && !kv.second.empty()) return kv.second;
    }
    return cfg.nominalFitFunc;
}

inline int GetCanonicalParameterIndex(const std::string &funcName, int iCanonical) {
    if (IsBGBWFunction(funcName)) {
        // canonical: beta, T, n, norm; AliPWGFunc: mass, beta, T, n, norm
        return iCanonical + 1;
    }
    if (funcName == "fLevi") {
        // canonical: T, n, norm; AliPWGFunc: norm, n, T, mass
        static const int map[] = {2, 1, 0};
        return (iCanonical >= 0 && iCanonical < 3) ? map[iCanonical] : -1;
    }
    if (funcName == "fBoltzmann" || funcName == "fPtExp") {
        // canonical: T, norm; AliPWGFunc: norm, T
        static const int map[] = {1, 0};
        return (iCanonical >= 0 && iCanonical < 2) ? map[iCanonical] : -1;
    }
    if (funcName == "fTsallisBW") {
        // canonical: beta, T, q, norm, ymax; AliPWGFunc: mass, beta, T, q, norm, ymax
        return (iCanonical >= 0 && iCanonical < 5) ? iCanonical + 1 : -1;
    }
    if (funcName == "fLogPolyPt" || funcName == "fLogPolyMt") {
        return (iCanonical >= 0 && iCanonical < 3) ? iCanonical : -1;
    }
    return iCanonical;
}

inline std::string GetCanonicalParameterName(const std::string &funcName, int iCanonical) {
    if (IsBGBWFunction(funcName)) {
        static const char *names[] = {"#beta", "T", "n", "Norm"};
        return (iCanonical >= 0 && iCanonical < 4) ? names[iCanonical] : Form("p%d", iCanonical);
    }
    if (funcName == "fLevi") {
        static const char *names[] = {"T", "n", "Norm"};
        return (iCanonical >= 0 && iCanonical < 3) ? names[iCanonical] : Form("p%d", iCanonical);
    }
    if (funcName == "fBoltzmann" || funcName == "fPtExp") {
        static const char *names[] = {"T", "Norm"};
        return (iCanonical >= 0 && iCanonical < 2) ? names[iCanonical] : Form("p%d", iCanonical);
    }
    if (funcName == "fTsallisBW") {
        static const char *names[] = {"#beta", "T", "q", "Norm", "ymax"};
        return (iCanonical >= 0 && iCanonical < 5) ? names[iCanonical] : Form("p%d", iCanonical);
    }
    if (funcName == "fLogPolyPt" || funcName == "fLogPolyMt") {
        static const char *names[] = {"a_{0}", "a_{1}", "a_{2}"};
        return (iCanonical >= 0 && iCanonical < 3) ? names[iCanonical] : Form("p%d", iCanonical);
    }
    return Form("p%d", iCanonical);
}

inline std::vector<std::string> BuildSpectrumParameterTextLines(
    const std::string &funcName,
    TF1 *f,
    const std::map<std::string, SpectrumFunctionConfig> &configuredPars) {
    std::vector<std::string> lines;
    if (!f) return lines;
    const SpectrumFunctionConfig parCfg = ResolveSpectrumFunctionConfig(funcName, configuredPars);
    const size_t nCanon = std::max({parCfg.initial.size(), parCfg.limits.size(), parCfg.fixed.size()});
    lines.push_back(funcName);
    for (size_t i = 0; i < nCanon; ++i) {
        const int ip = GetCanonicalParameterIndex(funcName, static_cast<int>(i));
        if (ip < 0 || ip >= f->GetNpar()) continue;
        const double value = f->GetParameter(ip);
        std::string range = (i < parCfg.fixed.size() && parCfg.fixed[i]) ? "fixed" : "free";
        if (range != "fixed" && i < parCfg.limits.size() && parCfg.limits[i].second > parCfg.limits[i].first) {
            range = Form("[%.3g, %.3g]", parCfg.limits[i].first, parCfg.limits[i].second);
        }
        lines.push_back(Form("  %s = %.4g, range %s",
                             GetCanonicalParameterName(funcName, static_cast<int>(i)).c_str(),
                             value,
                             range.c_str()));
    }
    return lines;
}

inline double ParameterFallbackSigma(TF1 *f, int ip);

inline std::vector<IntegralFitParameterRow> BuildIntegralFitParameterRows(
    const std::string &funcName,
    TF1 *f,
    const std::map<std::string, SpectrumFunctionConfig> &configuredPars,
    const TFitResultPtr *fitResult,
    bool isNominal,
    bool rejectedByChi2,
    bool rejectedByLowPt) {
    std::vector<IntegralFitParameterRow> rows;
    if (!f) return rows;

    const SpectrumFunctionConfig parCfg = ResolveSpectrumFunctionConfig(funcName, configuredPars);
    const size_t nCanon = std::max({parCfg.initial.size(), parCfg.limits.size(), parCfg.fixed.size()});
    const double chi2 = f->GetChisquare();
    const int ndf = f->GetNDF();
    const double chi2Ndf = ndf > 0 ? chi2 / static_cast<double>(ndf) : std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < nCanon; ++i) {
        const int ip = GetCanonicalParameterIndex(funcName, static_cast<int>(i));
        if (ip < 0 || ip >= f->GetNpar()) continue;
        IntegralFitParameterRow row;
        row.functionName = funcName;
        row.parameterName = GetCanonicalParameterName(funcName, static_cast<int>(i));
        row.parameterIndex = ip;
        row.value = f->GetParameter(ip);
        row.isFixed = i < parCfg.fixed.size() && parCfg.fixed[i];
        row.error = row.isFixed ? 0.0 : f->GetParError(ip);
        if (!row.isFixed && !(std::isfinite(row.error) && row.error > 0.0) && fitResult && fitResult->Get()) {
            const double fitErr = (*fitResult)->ParError(ip);
            if (std::isfinite(fitErr) && fitErr > 0.0) row.error = fitErr;
            if (!(std::isfinite(row.error) && row.error > 0.0)) {
                const TMatrixDSym cov = (*fitResult)->GetCovarianceMatrix();
                if (ip < cov.GetNrows() && cov(ip, ip) > 0.0) {
                    const double covErr = std::sqrt(cov(ip, ip));
                    if (std::isfinite(covErr) && covErr > 0.0) row.error = covErr;
                }
            }
        }
        if (!row.isFixed && !(std::isfinite(row.error) && row.error > 0.0)) {
            row.error = ParameterFallbackSigma(f, ip);
        }
        if (i < parCfg.limits.size() && parCfg.limits[i].second > parCfg.limits[i].first) {
            row.hasLimits = true;
            row.limitMin = parCfg.limits[i].first;
            row.limitMax = parCfg.limits[i].second;
        }
        row.chi2 = chi2;
        row.ndf = ndf;
        row.chi2Ndf = chi2Ndf;
        row.isNominal = isNominal;
        row.rejectedByChi2 = rejectedByChi2;
        row.rejectedByLowPt = rejectedByLowPt;
        rows.push_back(row);
    }
    return rows;
}

inline void ApplySpectrumFunctionConfig(TF1 *f,
                                        const std::string &funcName,
                                        const SpectrumFunctionConfig &cfg) {
    if (!f) return;
    for (size_t i = 0; i < cfg.initial.size(); ++i) {
        const int ip = GetCanonicalParameterIndex(funcName, static_cast<int>(i));
        if (ip >= 0 && ip < f->GetNpar()) f->SetParameter(ip, cfg.initial[i]);
    }
    for (size_t i = 0; i < cfg.limits.size(); ++i) {
        const int ip = GetCanonicalParameterIndex(funcName, static_cast<int>(i));
        if (ip < 0 || ip >= f->GetNpar()) continue;
        const auto &lim = cfg.limits[i];
        if (lim.second > lim.first) f->SetParLimits(ip, lim.first, lim.second);
    }
    for (size_t i = 0; i < cfg.fixed.size(); ++i) {
        if (!cfg.fixed[i]) continue;
        const int ip = GetCanonicalParameterIndex(funcName, static_cast<int>(i));
        if (ip < 0 || ip >= f->GetNpar()) continue;
        const double value = (i < cfg.initial.size()) ? cfg.initial[i] : f->GetParameter(ip);
        f->FixParameter(ip, value);
    }
}

} // namespace UnifiedAnalysis
