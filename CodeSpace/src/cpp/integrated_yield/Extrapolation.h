#pragma once

#include "Study.h"

namespace UnifiedAnalysis::integral_detail {

void IntegratedYieldStudy::Extrapolation() {
    // Extrapolation systematic from correlated Gaussian toys of fit params.
    // Only the unmeasured pT ranges are varied; measured bins are summed directly.
    const auto extrapRanges = BuildExtrapolationRanges(h, cfg, measuredEdges);
    const double extrapNom = IntegrateFunctionRanges(out.fNominal.get(), extrapRanges);

    std::vector<double> extrapYields;
    if (cfg.doSystematics && nominalFitResult.Get() && cfg.nCombinationsForExtrapolation > 0) {
        const bool trustFitCovariance = (static_cast<int>(nominalFitResult) == 0);
        if (!trustFitCovariance) {
            std::cout << "[Warn] IntegralYield: nominal fit status="
                      << static_cast<int>(nominalFitResult)
                      << " in " << input.groupTag
                      << ", use conservative diagonal fallback for extrap toys" << std::endl;
        }
        const int nPar = out.fNominal ? out.fNominal->GetNpar() : 0;
        if (nPar > 0) {
            TMatrixDSym cov = nominalFitResult->GetCovarianceMatrix();
            const SpectrumFunctionConfig nominalParCfg =
                ResolveSpectrumFunctionConfig(usedNominalName, activeFitFuncParameters);
            const int normParIndex =
                GetCanonicalParameterIndex(usedNominalName, GetCanonicalNormIndex(usedNominalName));
            std::vector<int> freePars;
            for (int ip = 0; ip < nPar; ++ip) {
                if (ip == normParIndex) continue;
                const bool fixedPar = IsParameterFixedByLimits(out.fNominal.get(), ip);
                const double tf1Err = out.fNominal->GetParError(ip);
                const double fitErr = nominalFitResult->ParError(ip);
                const double covErr = (ip < cov.GetNrows() && cov(ip, ip) > 0.0) ? std::sqrt(cov(ip, ip)) : 0.0;
                const double fallbackErr = ParameterFallbackSigma(out.fNominal.get(), ip);
                const bool hasUncertainty = trustFitCovariance
                                                ? ((std::isfinite(tf1Err) && tf1Err > 0.0) ||
                                                   (std::isfinite(fitErr) && fitErr > 0.0) ||
                                                   (std::isfinite(covErr) && covErr > 0.0) ||
                                                   (std::isfinite(fallbackErr) && fallbackErr > 0.0))
                                                : (std::isfinite(fallbackErr) && fallbackErr > 0.0);
                if (!fixedPar && hasUncertainty) {
                    freePars.push_back(ip);
                }
            }

            std::vector<double> thetaFull(static_cast<size_t>(nPar), 0.0);
            for (int ip = 0; ip < nPar; ++ip) thetaFull[static_cast<size_t>(ip)] = out.fNominal->GetParameter(ip);

            if (freePars.empty()) {
                std::cout << "[Warn] IntegralYield: no free parameters with finite errors for extrap toys in "
                          << input.groupTag << std::endl;
            } else {
                if (normParIndex >= 0 && normParIndex < nPar) {
                    std::cout << "[Info] IntegralYield: extrap toys in " << input.groupTag
                              << " sample shape parameters only; norm parameter p" << normParIndex
                              << " is refitted to measured spectrum for each toy" << std::endl;
                }
                TMatrixDSym covFree(static_cast<int>(freePars.size()));
                TVectorD thetaHat(static_cast<int>(freePars.size()));
                for (size_t i = 0; i < freePars.size(); ++i) {
                    thetaHat[static_cast<int>(i)] = out.fNominal->GetParameter(freePars[i]);
                    for (size_t j = 0; j < freePars.size(); ++j) {
                        const int ip = freePars[i];
                        const int jp = freePars[j];
                        covFree(static_cast<int>(i), static_cast<int>(j)) =
                            (ip < cov.GetNrows() && jp < cov.GetNcols()) ? cov(ip, jp) : 0.0;
                    }
                }

                TMatrixDSymEigen eigen(covFree);
                const TVectorD eigenValues = eigen.GetEigenValues();
                const TMatrixD eigenVectors = eigen.GetEigenVectors();
                bool validEigenBasis = trustFitCovariance;
                bool hasPositiveEigenValue = false;
                for (int i = 0; i < eigenValues.GetNrows(); ++i) {
                    if (!std::isfinite(eigenValues[i]) || eigenValues[i] < -1e-18) {
                        validEigenBasis = false;
                        break;
                    }
                    if (eigenValues[i] > 0.0) hasPositiveEigenValue = true;
                }
                if (!hasPositiveEigenValue) validEigenBasis = false;

                TRandom3 rand(static_cast<UInt_t>(randomSeed));
                const int barLenEx = 20;
                if (!validEigenBasis) {
                    std::cout << "[Warn] IntegralYield: invalid covariance eigenbasis for extrap toys in "
                              << input.groupTag << ", fallback to diagonal parameter errors" << std::endl;
                }
                const double nominalSpectrumChi2Ndf = ComputeSpectrumChi2Ndf(h, out.fNominal.get(), fitMin, fitMax);
                const double extrapToyMaxChi2Ndf =
                    (std::isfinite(cfg.extrapToyMaxChi2Ndf) && cfg.extrapToyMaxChi2Ndf > 0.0)
                        ? cfg.extrapToyMaxChi2Ndf
                        : std::max(5.0, 2.0 * nominalSpectrumChi2Ndf + 1.0);
                int rejectedByMeasuredShape = 0;
                for (int k = 0; k < cfg.nCombinationsForExtrapolation; ++k) {
                    bool acceptedToy = false;
                    if (validEigenBasis) {
                        for (int attempt = 0; attempt < 200 && !acceptedToy; ++attempt) {
                            TVectorD independentShift(static_cast<int>(freePars.size()));
                            for (int i = 0; i < static_cast<int>(freePars.size()); ++i) {
                                const double sigma = std::sqrt(std::max(0.0, eigenValues[i]));
                                independentShift[i] = rand.Gaus(0.0, sigma);
                            }

                            TVectorD theta = thetaHat + eigenVectors * independentShift;
                            bool inRange = true;
                            for (size_t i = 0; i < freePars.size(); ++i) {
                                const double value = theta[static_cast<int>(i)];
                                if (!std::isfinite(value) ||
                                    !IsWithinActiveParLimits(out.fNominal.get(), freePars[i], value)) {
                                    inRange = false;
                                    break;
                                }
                            }
                            if (!inRange) continue;
                            for (size_t i = 0; i < freePars.size(); ++i) {
                                out.fNominal->SetParameter(freePars[i], theta[static_cast<int>(i)]);
                            }
                            SeedSpectrumNormFromHistogram(h,
                                                          out.fNominal.get(),
                                                          usedNominalName,
                                                          nominalParCfg,
                                                          fitMin,
                                                          fitMax);
                            acceptedToy = true;
                        }
                    } else {
                        for (int attempt = 0; attempt < 200 && !acceptedToy; ++attempt) {
                            std::vector<double> thetaCandidate;
                            thetaCandidate.reserve(freePars.size());
                            bool inRange = true;
                            for (int ip : freePars) {
                                const double tf1Err = out.fNominal->GetParError(ip);
                                const double fitErr = nominalFitResult->ParError(ip);
                                const double covErr = (ip < cov.GetNrows() && cov(ip, ip) > 0.0) ? std::sqrt(cov(ip, ip)) : 0.0;
                                double sigma = ParameterFallbackSigma(out.fNominal.get(), ip);
                                if (trustFitCovariance) {
                                    sigma = (std::isfinite(fitErr) && fitErr > 0.0) ? fitErr : tf1Err;
                                    if (!(std::isfinite(sigma) && sigma > 0.0)) sigma = covErr;
                                    if (!(std::isfinite(sigma) && sigma > 0.0)) sigma = ParameterFallbackSigma(out.fNominal.get(), ip);
                                }
                                const double value = rand.Gaus(thetaFull[static_cast<size_t>(ip)], sigma);
                                thetaCandidate.push_back(value);
                                if (!std::isfinite(value) ||
                                    !IsWithinActiveParLimits(out.fNominal.get(), ip, value)) {
                                    inRange = false;
                                    break;
                                }
                            }
                            if (!inRange) continue;
                            for (size_t i = 0; i < freePars.size(); ++i) {
                                out.fNominal->SetParameter(freePars[i], thetaCandidate[i]);
                            }
                            SeedSpectrumNormFromHistogram(h,
                                                          out.fNominal.get(),
                                                          usedNominalName,
                                                          nominalParCfg,
                                                          fitMin,
                                                          fitMax);
                            acceptedToy = true;
                        }
                    }
                    if (!acceptedToy) continue;

                    const double yExtrapToy = IntegrateFunctionRanges(out.fNominal.get(), extrapRanges);
                    const double toyChi2Ndf = ComputeSpectrumChi2Ndf(h, out.fNominal.get(), fitMin, fitMax);
                    if (std::isfinite(yExtrapToy) &&
                        yExtrapToy >= 0.0 &&
                        std::isfinite(toyChi2Ndf) &&
                        toyChi2Ndf <= extrapToyMaxChi2Ndf) {
                        extrapYields.push_back(yExtrapToy);
                    } else {
                        ++rejectedByMeasuredShape;
                    }

                    const int filledEx = static_cast<int>(std::round(static_cast<double>(k + 1) /
                                                                     static_cast<double>(cfg.nCombinationsForExtrapolation) * barLenEx));
                    std::string barEx(static_cast<size_t>(std::max(0, filledEx)), '<');
                    std::cout << "\r[Info] Integral " << input.groupTag
                              << " extrap toys " << (k + 1) << "/" << cfg.nCombinationsForExtrapolation
                              << " " << barEx << std::flush;
                }
                std::cout << std::endl;
                if (rejectedByMeasuredShape > 0) {
                    std::cout << "[Info] IntegralYield: rejected " << rejectedByMeasuredShape
                              << " extrap toys in " << input.groupTag
                              << " by measured-spectrum compatibility (max chi2/ndf="
                              << extrapToyMaxChi2Ndf << ")" << std::endl;
                }

                for (int ip = 0; ip < nPar; ++ip) out.fNominal->SetParameter(ip, thetaFull[static_cast<size_t>(ip)]);
            }
        }
    }

    if (cfg.doSystematics) {
        out.cExtrapolation = std::make_unique<TCanvas>(("c_integral_extrap_" + input.groupTag).c_str(), "", 900, 700);
        out.cExtrapolation->cd();
    }
    if (cfg.doSystematics && !extrapYields.empty()) {
        double rMin = *std::min_element(extrapYields.begin(), extrapYields.end());
        double rMax = *std::max_element(extrapYields.begin(), extrapYields.end());
        if (!(rMax > rMin)) {
            rMin -= 1e-9;
            rMax += 1e-9;
        }
        out.hExtrapRatioDist = std::make_unique<TH1D>(("h_integral_extrap_unmeasured_" + input.groupTag).c_str(),
                                                      ";Y_{unmeasured}^{toy};Entries",
                                                      60,
                                                      rMin,
                                                      rMax);
        out.hExtrapRatioDist->SetDirectory(nullptr);
        out.hExtrapRatioDist->SetStats(false);
        out.hExtrapRatioDist->SetLineColor(kBlack);
        out.hExtrapRatioDist->SetLineWidth(2);
        for (double yv : extrapYields) out.hExtrapRatioDist->Fill(yv);

        TBox *bandGauss = nullptr;
        TLine *lineStd = nullptr;
        std::unique_ptr<TF1> fgaus;
        double gausMean = std::numeric_limits<double>::quiet_NaN();
        double gausSigma = std::numeric_limits<double>::quiet_NaN();
        double gausChi2Ndf = std::numeric_limits<double>::infinity();
        bool gausAccepted = false;

        const double yTop = std::max(1.0, out.hExtrapRatioDist->GetMaximum()) * 1.02;
        lineStd = new TLine(extrapNom, 0.0, extrapNom, yTop);
        lineStd->SetLineColor(kRed + 2);
        lineStd->SetLineWidth(2);

        const double initMean = out.hExtrapRatioDist->GetMean();
        const double initSigma = std::max(out.hExtrapRatioDist->GetRMS(), 1e-9);
        fgaus = std::make_unique<TF1>((input.groupTag + "_f_extrap_lowpt_gaus").c_str(),
                                      "gaus",
                                      out.hExtrapRatioDist->GetXaxis()->GetXmin(),
                                      out.hExtrapRatioDist->GetXaxis()->GetXmax());
        fgaus->SetParameters(out.hExtrapRatioDist->GetMaximum(), initMean, initSigma);
        auto fitRes = out.hExtrapRatioDist->Fit(fgaus.get(), "QSN0");
        gausChi2Ndf = ComputeChi2Ndf(fgaus.get());
        GaussianUncertaintyDecision gaussDecision;
        gausAccepted = AcceptGaussianFit(fitRes, fgaus.get(), out.hExtrapRatioDist.get(),
                                         cfg.gaussFitMaxChi2Ndf, &gaussDecision);
        std::cout << "[Info] GaussianUncertainty: " << out.cExtrapolation->GetName() << " "
                  << FormatGaussianUncertaintyDecision(gaussDecision) << std::endl;
        if (static_cast<int>(fitRes) == 0 && fgaus) {
            fgaus->SetLineColor(kGreen + 3);
            fgaus->SetLineWidth(2);
            fgaus->SetLineStyle(gausAccepted ? kSolid : kDashed);
            gausMean = fgaus->GetParameter(1);
            gausSigma = std::abs(fgaus->GetParameter(2));
            if (std::isfinite(gausMean) && std::isfinite(gausSigma) && gausSigma > 0.0) {
                bandGauss = new TBox(gausMean - gausSigma, 0.0, gausMean + gausSigma, yTop);
                bandGauss->SetFillStyle(3005);
                bandGauss->SetFillColor(kGreen + 1);
                bandGauss->SetLineColor(kGreen + 3);
            }
        }

        out.hExtrapRatioDist->Draw("HIST");
        if (bandGauss) bandGauss->Draw("same");
        if (fgaus && static_cast<int>(fitRes) == 0) fgaus->DrawCopy("same");
        if (lineStd) lineStd->Draw("same");
        out.hExtrapRatioDist->Draw("HIST SAME");

        auto legEx = std::make_unique<TLegend>(0.56, 0.70, 0.90, 0.90);
        legEx->SetBorderSize(0);
        legEx->SetFillStyle(0);
        legEx->SetTextFont(42);
        legEx->AddEntry(out.hExtrapRatioDist.get(), "Unmeasured yield toys", "l");
        if (lineStd) legEx->AddEntry(lineStd, "Std unmeasured yield", "l");
        if (bandGauss) legEx->AddEntry(bandGauss, "Gauss #pm1#sigma", "f");
        if (fgaus && static_cast<int>(fitRes) == 0) {
            legEx->AddEntry(fgaus.get(), gausAccepted ? "Gauss fit" : "Gauss fit rejected", "l");
        }
        legEx->DrawClone();

        auto paveEx = std::make_unique<TPaveText>(0.14, 0.64, 0.48, 0.90, "NDC");
        paveEx->SetBorderSize(0);
        paveEx->SetFillStyle(0);
        paveEx->SetTextAlign(12);
        paveEx->SetTextFont(42);
        paveEx->AddText(Form("Cen: %.0f-%.0f%%", input.cenMin, input.cenMax));
        for (const auto &range : extrapRanges) {
            paveEx->AddText(Form("Unmeasured: [%.2f, %.2f]", range.first, range.second));
        }
        paveEx->AddText(Form("Std Y_{unmeas} = %.4e", extrapNom));
        if (std::isfinite(gausMean) && std::isfinite(gausSigma)) {
            paveEx->AddText(Form("Gauss #mu = %.4e", gausMean));
            paveEx->AddText(Form("Gauss #sigma = %.4e", gausSigma));
        }
        if (std::isfinite(gausChi2Ndf)) {
            paveEx->AddText(Form("Gauss #chi^{2}/ndf = %.2f (%s)",
                                 gausChi2Ndf,
                                 gausAccepted ? "used" : "RMS used"));
        }
        paveEx->AddText(("Estimator: " + gaussDecision.estimator).c_str());
        if (!gausAccepted) {
            const auto firstReason = gaussDecision.reason.substr(0, gaussDecision.reason.find(','));
            paveEx->AddText(("RMS reason: " + firstReason).c_str());
        }
        paveEx->AddText(Form("Hist RMS = %.4e", out.hExtrapRatioDist->GetRMS()));
        paveEx->DrawClone();
        // Attach after the first histogram Draw, which clears earlier primitives.
        auto gaussDiagnostics = MakeGaussianUncertaintyDiagnostics(
            std::string(out.cExtrapolation->GetName()) + "_gaussian_uncertainty", gaussDecision);
        out.cExtrapolation->GetListOfPrimitives()->Add(gaussDiagnostics.release());

        out.systExtrapolation = (gausAccepted && std::isfinite(gausSigma) && gausSigma > 0.0)
                                     ? gausSigma
                                     : out.hExtrapRatioDist->GetRMS();
    } else if (cfg.doSystematics) {
        out.systExtrapolation = 0.0;
        std::cout << "[Warn] IntegralYield: empty extrapolation yield distribution for "
                  << input.groupTag << std::endl;
    } else {
        out.systExtrapolation = 0.0;
        std::cout << "[Info] IntegralYield: extrapolation systematic skipped for "
                  << input.groupTag << " because execution.do_systematics=false" << std::endl;
    }
}

} // namespace UnifiedAnalysis::integral_detail
