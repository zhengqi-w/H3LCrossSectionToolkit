#pragma once

#include "Dependencies.h"
#include "Groups.h"

namespace UnifiedAnalysis { namespace {

struct BlastWavePostFit {
    std::unique_ptr<TF1> fit;
    std::unique_ptr<TCanvas> canvas;
    SpectrumMeanPtResult meanPt;
};

BlastWavePostFit BuildBlastWavePostFit(const GroupContext &group,
                                       TH1D *hCorr,
                                       const IntegralYieldConfig &fitConfig,
                                       double meanPtMin = 0.0,
                                       double meanPtMax = 100.0) {
    BlastWavePostFit out;
    if (!hCorr || group.items.empty()) return out;

    const double fitMin = group.items.front().ptMin;
    const double fitMax = group.items.back().ptMax;
    if (!(fitMax > fitMin)) return out;

    const std::string cleanName = SanitizeName(group.dirName);
    const double cenMin = group.items.front().cenMin;
    const double cenMax = group.items.front().cenMax;
    const auto activeFitParameters = ResolveCentralityFitFunctionParameters(fitConfig, cenMin, cenMax);
    TFitResultPtr fitResult;
    auto raw = FitSpectrumFunctionBestSeed(hCorr,
                                           "fBGBW",
                                           cleanName + "_std_bgbw",
                                           activeFitParameters,
                                           fitMin,
                                           fitMax,
                                           &fitResult,
                                           fitConfig.useMinosErrors,
                                           &fitConfig);
    if (!raw) return out;
    raw->SetName(("f_bgbw_" + cleanName).c_str());
    out.fit = std::move(raw);
    out.meanPt = ComputeSpectrumMeanPt(out.fit.get(), meanPtMin, meanPtMax, fitResult.Get());

    out.fit->SetRange(0.0, 10.0);
    std::vector<std::string> parameterLines =
        BuildSpectrumParameterTextLines("fBGBW", out.fit.get(), activeFitParameters);
    if (!parameterLines.empty()) parameterLines.erase(parameterLines.begin());
    out.canvas = MakeBlastWaveFitCanvas("c_bgbw_fit_" + cleanName,
                                        hCorr,
                                        out.fit.get(),
                                        cenMin,
                                        cenMax,
                                        parameterLines);
    return out;
}

struct ExpoPostFit {
    std::unique_ptr<TF1> fit;
    std::unique_ptr<TCanvas> canvas;
    bool hasTau{false};
    double tauPs{0.0};
    double tauPsErr{0.0};
    bool hasChi2Ndf{false};
    double chi2Ndf{0.0};
    int ndf{0};
};

ExpoPostFit BuildExponentialPostFit(const std::string &tag,
                                    TH1D *hCorr,
                                    double fitMin,
                                    double fitMax,
                                    const std::string &xTitle) {
    ExpoPostFit out;
    if (!hCorr || !(fitMax > fitMin)) return out;

    const std::string cleanName = SanitizeName(tag);
    out.fit = std::make_unique<TF1>(("f_exp_" + cleanName).c_str(), "[0]*exp(-x/[1])", fitMin, fitMax);
    out.fit->SetParName(0, "N0");
    out.fit->SetParName(1, "tau");
    out.fit->SetParameter(0, std::max(1.0, hCorr->GetMaximum()));
    out.fit->SetParameter(1, 8.0);
    out.fit->SetParLimits(0, 0.0, std::max(1e9, hCorr->GetMaximum() * 1e4));
    out.fit->SetParLimits(1, 1e-6, 1e4);

    hCorr->Fit(out.fit.get(), "QIS0R");
    const double tauCm = out.fit->GetParameter(1);
    const double tauCmErr = out.fit->GetParError(1);
    out.tauPs = tauCm / kSpeedOfLightCmPerPs;
    out.tauPsErr = tauCmErr / kSpeedOfLightCmPerPs;
    out.hasTau = std::isfinite(out.tauPs) && std::isfinite(out.tauPsErr);
    const double chi2 = out.fit->GetChisquare();
    out.ndf = out.fit->GetNDF();
    out.chi2Ndf = (out.ndf > 0 && std::isfinite(chi2)) ? chi2 / static_cast<double>(out.ndf) : 0.0;
    out.hasChi2Ndf = out.ndf > 0 && std::isfinite(out.chi2Ndf);

    out.canvas = MakeExponentialFitCanvas("c_exp_fit_" + cleanName,
                                          hCorr,
                                          out.fit.get(),
                                          xTitle,
                                          out.tauPs,
                                          out.tauPsErr);
    return out;
}

} // namespace
} // namespace UnifiedAnalysis
