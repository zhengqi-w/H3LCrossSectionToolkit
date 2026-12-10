#pragma once

#include "Dependencies.h"
#include "RunState.h"
#include "RootOutput.h"
#include "SpectrumOverviews.h"

namespace UnifiedAnalysis { namespace {

void WriteSpectrumSummary(const SpectrumRunContext &context, SpectrumRunState &state) {
    const auto &cfg = context.cfg;
    const auto &runCfg = context.runCfg;
    const auto &corrCfg = context.corrCfg;
    const auto &modeName = context.modeName;
    const auto &outputDir = context.outputDir;
    const auto &csvPath = context.csvPath;
    const auto &integratedYieldCsvPath = context.integratedYieldCsvPath;
    const auto &captureOnly = context.captureOnly;
    const auto &frozenAbsorptionFile = context.frozenAbsorptionFile;
    const auto &frozenAbsorptionGroups = context.frozenAbsorptionGroups;
    const auto &isSpectrumMode = context.isSpectrumMode;
    const auto &isLifetimeMode = context.isLifetimeMode;
    const auto &applyBrSystematic = context.applyBrSystematic;
    const auto &periodTag = context.periodTag;
    auto &fout = context.fout;
    auto *ratioCapture = context.ratioCapture;
    auto &ptCtAccCache = state.ptCtAccCache;
    auto &radCtAccCache = state.radCtAccCache;
    auto &ptCtAbsoCache = state.ptCtAbsoCache;
    auto &radCtAbsoCache = state.radCtAbsoCache;
    auto &spectrumAccCache = state.spectrumAccCache;
    auto &spectrumEvtSigLossCache = state.spectrumEvtSigLossCache;
    auto &rdfCache = state.rdfCache;
    auto &onTheFlyQaColumns = state.onTheFlyQaColumns;
    auto &onTheFlyAccumulator = state.onTheFlyAccumulator;
    auto &trailLog = state.trailLog;
    auto &hTauPerPt = state.hTauPerPt;
    auto &hTauPerRad = state.hTauPerRad;
    auto &hExpChi2NdfPerPt = state.hExpChi2NdfPerPt;
    auto &hExpChi2NdfPerRad = state.hExpChi2NdfPerRad;
    auto &integralSummaryRows = state.integralSummaryRows;
    auto &integralFitParameterRows = state.integralFitParameterRows;
    auto &totalRawOverNevts = state.totalRawOverNevts;
    auto &totalEventsOverNevts = state.totalEventsOverNevts;
    auto &totalRawErr2OverNevts = state.totalRawErr2OverNevts;
    if (isSpectrumMode && totalEventsOverNevts > 0.0) {
        const double rawErrAll = std::sqrt(std::max(0.0, totalRawErr2OverNevts));
        auto hAll = MakeRawOverNevtsHist("h_raw_over_nevents_all",
                                         totalRawOverNevts,
                                         rawErrAll,
                                         totalEventsOverNevts,
                                         "all_centralities");
        auto cAll = MakeRawOverNevtsCanvas("c_raw_over_nevents_all",
                                           hAll.get(),
                                           totalRawOverNevts,
                                           rawErrAll,
                                           totalEventsOverNevts,
                                           "all_centralities",
                                           periodTag);
        TDirectory *summaryDir = fout.GetDirectory("summary");
        if (summaryDir) {
            fout.cd();
            fout.Delete("summary;*");
        }
        summaryDir = fout.GetDirectory("summary");
        if (!summaryDir) summaryDir = fout.mkdir("summary");
        if (summaryDir) {
            TDirectory *stdDir = summaryDir->GetDirectory("std");
            if (!stdDir) stdDir = summaryDir->mkdir("std");
            if (stdDir) {
                stdDir->cd();
                if (hAll) hAll->Write("h_raw_over_nevents_all", TObject::kOverwrite);
                if (cAll) cAll->Write("c_raw_over_nevents_all", TObject::kOverwrite);
            }
        }
    }

    if (isSpectrumMode && !integralSummaryRows.empty()) {
        std::vector<double> cenEdges = runCfg.cenBins;
        if (cenEdges.size() < 2) {
            cenEdges.clear();
            cenEdges.push_back(integralSummaryRows.front().cenMin);
            for (const auto &row : integralSummaryRows) cenEdges.push_back(row.cenMax);
        }

        auto hIntegralStat = std::make_unique<TH1D>("h_integral_yield_stat", ";Centrality (%);Integrated yield", static_cast<int>(cenEdges.size() - 1), cenEdges.data());
        auto hIntegralSys = std::make_unique<TH1D>("h_integral_yield_sys", ";Centrality (%);Integrated yield", static_cast<int>(cenEdges.size() - 1), cenEdges.data());
        auto hIntegralSysRatio = std::make_unique<TH1D>("h_integral_yield_sys_ratio", ";Centrality (%);Total sys / integrated yield", static_cast<int>(cenEdges.size() - 1), cenEdges.data());
        auto hSystFractionSummary = std::make_unique<TH1D>("h_integral_syst_fraction_summary", ";Systematic source;Average fraction (%)", 5, 0.5, 5.5);
        std::array<std::unique_ptr<TH1D>, 6> hSystFractionVsCen;
        const std::array<std::string, 6> systNames = {"Extrap", "FitFunc", "Absorption", "CorrTrails", "Branching", "Total"};
        const std::array<int, 6> systColors = {kRed + 1, kBlue + 1, kMagenta + 1, kGreen + 2, kOrange + 7, kBlack};
        for (size_t i = 0; i < hSystFractionVsCen.size(); ++i) {
            hSystFractionVsCen[i] = std::make_unique<TH1D>(("h_integral_syst_fraction_vs_centrality_" + systNames[i]).c_str(),
                                                           ";Centrality (%);Uncertainty / integrated yield (%)",
                                                           static_cast<int>(cenEdges.size() - 1),
                                                           cenEdges.data());
            hSystFractionVsCen[i]->SetDirectory(nullptr);
            hSystFractionVsCen[i]->SetStats(false);
            hSystFractionVsCen[i]->SetLineColor(systColors[i]);
            hSystFractionVsCen[i]->SetMarkerColor(systColors[i]);
            hSystFractionVsCen[i]->SetMarkerStyle(i == 5 ? 20 : 24 + static_cast<int>(i));
            hSystFractionVsCen[i]->SetLineWidth(i == 5 ? 3 : 2);
        }

        hIntegralStat->SetDirectory(nullptr);
        hIntegralSys->SetDirectory(nullptr);
        hIntegralSysRatio->SetDirectory(nullptr);
        hSystFractionSummary->SetDirectory(nullptr);
        hIntegralStat->SetStats(false);
        hIntegralSys->SetStats(false);
        hIntegralSysRatio->SetStats(false);
        hSystFractionSummary->SetStats(false);
        hSystFractionSummary->GetXaxis()->SetBinLabel(1, "Extrap");
        hSystFractionSummary->GetXaxis()->SetBinLabel(2, "FitFunc");
        hSystFractionSummary->GetXaxis()->SetBinLabel(3, "Absorption");
        hSystFractionSummary->GetXaxis()->SetBinLabel(4, "CorrTrails");
        hSystFractionSummary->GetXaxis()->SetBinLabel(5, "Branching");

        std::array<double, 5> fracSums{0.0, 0.0, 0.0, 0.0, 0.0};
        int fracCount = 0;
        for (const auto &row : integralSummaryRows) {
            const double x = 0.5 * (row.cenMin + row.cenMax);
            const int ib = hIntegralStat->FindBin(x);
            hIntegralStat->SetBinContent(ib, row.value);
            hIntegralStat->SetBinError(ib, row.statErr);
            hIntegralSys->SetBinContent(ib, row.value);
            hIntegralSys->SetBinError(ib, row.systTotal);
            hIntegralSysRatio->SetBinContent(ib, (std::abs(row.value) > 0.0) ? (row.systTotal / std::abs(row.value)) : 0.0);

            if (std::abs(row.value) > 0.0) {
                const std::array<double, 6> fracs = {
                    100.0 * row.systExtrap / std::abs(row.value),
                    100.0 * row.systFitFunc / std::abs(row.value),
                    100.0 * row.systAbsorption / std::abs(row.value),
                    100.0 * row.systTrails / std::abs(row.value),
                    100.0 * row.systBranching / std::abs(row.value),
                    100.0 * row.systTotal / std::abs(row.value)};
                for (size_t i = 0; i < fracs.size(); ++i) {
                    hSystFractionVsCen[i]->SetBinContent(ib, fracs[i]);
                }
                fracSums[0] += fracs[0];
                fracSums[1] += fracs[1];
                fracSums[2] += fracs[2];
                fracSums[3] += fracs[3];
                fracSums[4] += fracs[4];
                ++fracCount;
            }
        }
        if (fracCount > 0) {
            for (int i = 0; i < 5; ++i) {
                hSystFractionSummary->SetBinContent(i + 1, fracSums[static_cast<size_t>(i)] / static_cast<double>(fracCount));
            }
        }

        auto sortedIntegralSummaryRows = integralSummaryRows;
        std::sort(sortedIntegralSummaryRows.begin(), sortedIntegralSummaryRows.end(),
                  [](const IntegralSummaryRow &a, const IntegralSummaryRow &b) {
                      if (a.cenMin != b.cenMin) return a.cenMin < b.cenMin;
                      return a.cenMax < b.cenMax;
                  });

        {
            std::ofstream intCsv(integratedYieldCsvPath);
            if (intCsv.is_open()) {
                intCsv << std::setprecision(12);
                intCsv << "centrality_min,centrality_max,integrated_yield,stat_err,";
                intCsv << "syst_extrapolation_abs,syst_fit_function_abs,syst_absorption_abs,syst_correction_trails_abs,syst_branching_abs,syst_total_abs,";
                intCsv << "stat_ratio,syst_extrapolation_ratio,syst_fit_function_ratio,syst_absorption_ratio,syst_correction_trails_ratio,syst_branching_ratio,syst_total_ratio\n";
                for (const auto &row : sortedIntegralSummaryRows) {
                    AppendIntegratedYieldCsvRow(intCsv,
                                                row.cenMin,
                                                row.cenMax,
                                                row.value,
                                                row.statErr,
                                                row.systExtrap,
                                                row.systFitFunc,
                                                row.systAbsorption,
                                                row.systTrails,
                                                row.systBranching,
                                                row.systTotal);
                }
            }
        }

        const auto formatCentrality = [](double cmin, double cmax) {
            std::ostringstream os;
            os << FormatTitleNumber(cmin) << "--" << FormatTitleNumber(cmax);
            return os.str();
        };
        const auto formatPercent = [](double ratio) {
            std::ostringstream os;
            os << std::fixed << std::setprecision(2) << 100.0 * ratio;
            return os.str();
        };
        const auto formatScientificLatex = [](double value) {
            if (!std::isfinite(value) || value == 0.0) return std::string("$0$");
            const double absValue = std::abs(value);
            const int exponent = static_cast<int>(std::floor(std::log10(absValue)));
            const double mantissa = value / std::pow(10.0, exponent);
            std::ostringstream os;
            os << "$" << std::fixed << std::setprecision(3) << mantissa
               << " \\times 10^{" << exponent << "}$";
            return os.str();
        };
        const auto formatParameterValue = [](double value) {
            if (!std::isfinite(value)) return std::string("--");
            const double absValue = std::abs(value);
            std::ostringstream os;
            if ((absValue > 0.0 && absValue < 1e-3) || absValue >= 1e4) {
                os << std::scientific << std::setprecision(3) << value;
            } else {
                os << std::fixed << std::setprecision(4) << value;
            }
            return os.str();
        };
        const auto formatParameterLatex = [&](double value, double err) {
            if (!std::isfinite(value)) return std::string("--");
            if (std::isfinite(err) && err > 0.0) {
                return "$" + formatParameterValue(value) + " \\pm " + formatParameterValue(err) + "$";
            }
            return "$" + formatParameterValue(value) + "$";
        };
        const auto formatParameterNameLatex = [](const std::string &name) {
            if (name == "#beta") return std::string("$\\beta$");
            if (name == "Norm") return std::string("Norm.");
            return std::string("$") + name + "$";
        };
        const auto formatChi2NdfLatex = [&](double chi2, int ndf) {
            if (!std::isfinite(chi2) || ndf < 0) return std::string("--");
            return formatParameterValue(chi2) + " (" + std::to_string(ndf) + ")";
        };
        const auto formatFitStatus = [](const IntegralFitParameterRow &row) {
            if (row.isFixed) {
                if (row.isNominal) return std::string("nominal fixed");
                return std::string("fixed");
            }
            if (row.isNominal) return std::string("nominal");
            if (row.rejectedByChi2 && row.rejectedByLowPt) return std::string("rejected chi2 low-pT");
            if (row.rejectedByChi2) return std::string("rejected chi2");
            if (row.rejectedByLowPt) return std::string("rejected low-pT");
            return std::string("accepted");
        };

        const std::filesystem::path integratedYieldDir = std::filesystem::path(integratedYieldCsvPath).parent_path();
        const std::filesystem::path integratedYieldSystTexPath = integratedYieldDir / "integrated_yield_syst_table.tex";
        const std::filesystem::path integratedYieldFinalTexPath = integratedYieldDir / "integrated_yield_final_table.tex";
        const std::filesystem::path fitParameterCsvPath = integratedYieldDir / "fit_function_parameters.csv";
        const std::filesystem::path fitParameterTexPath = integratedYieldDir / "fit_function_parameters_table.tex";
        const std::filesystem::path bgbwParameterTexPath = integratedYieldDir / "bgbw_fit_parameters_table.tex";

        {
            std::ofstream systTex(integratedYieldSystTexPath);
            if (systTex.is_open()) {
                systTex << "% Auto-generated by UnifiedTaskRunner from integrated_yield_summary.csv.\n";
                systTex << "% Do not edit by hand; rerun the workflow instead.\n";
                systTex << "\\begin{tabular}{c|cccccc}\n";
                systTex << "    \\hline\n";
                systTex << "    Centrality (\\%) & Extrapolation (\\%) & Fit function (\\%) & Absorption (\\%) & Selection/trials (\\%) & Branching ratio (\\%) & Total syst. (\\%) \\\\\n";
                systTex << "    \\hline\n";
                for (const auto &row : sortedIntegralSummaryRows) {
                    const double den = std::abs(row.value);
                    const auto ratio = [den](double v) { return den > 0.0 ? v / den : 0.0; };
                    systTex << "    " << formatCentrality(row.cenMin, row.cenMax)
                            << " & " << formatPercent(ratio(row.systExtrap))
                            << " & " << formatPercent(ratio(row.systFitFunc))
                            << " & " << formatPercent(ratio(row.systAbsorption))
                            << " & " << formatPercent(ratio(row.systTrails))
                            << " & " << formatPercent(ratio(row.systBranching))
                            << " & " << formatPercent(ratio(row.systTotal))
                            << " \\\\\n";
                }
                systTex << "    \\hline\n";
                systTex << "\\end{tabular}\n";
                std::cout << "[Info] Wrote LaTeX table fragment: " << integratedYieldSystTexPath << std::endl;
            }
        }

        {
            std::ofstream finalTex(integratedYieldFinalTexPath);
            if (finalTex.is_open()) {
                finalTex << "% Auto-generated by UnifiedTaskRunner from integrated_yield_summary.csv.\n";
                finalTex << "% Do not edit by hand; rerun the workflow instead.\n";
                finalTex << "\\begin{tabular}{c|ccc}\n";
                finalTex << "    \\hline\n";
                finalTex << "    Centrality (\\%) & Integrated yield & Stat. unc. & Syst. unc. \\\\\n";
                finalTex << "    \\hline\n";
                for (const auto &row : sortedIntegralSummaryRows) {
                    finalTex << "    " << formatCentrality(row.cenMin, row.cenMax)
                             << " & " << formatScientificLatex(row.value)
                             << " & " << formatScientificLatex(row.statErr)
                             << " & " << formatScientificLatex(row.systTotal)
                             << " \\\\\n";
                }
                finalTex << "    \\hline\n";
                finalTex << "\\end{tabular}\n";
                std::cout << "[Info] Wrote LaTeX table fragment: " << integratedYieldFinalTexPath << std::endl;
            }
        }

        if (!integralFitParameterRows.empty()) {
            auto sortedFitParameterRows = integralFitParameterRows;
            std::sort(sortedFitParameterRows.begin(), sortedFitParameterRows.end(),
                      [](const IntegralFitParameterSummaryRow &a, const IntegralFitParameterSummaryRow &b) {
                          if (a.cenMin != b.cenMin) return a.cenMin < b.cenMin;
                          if (a.cenMax != b.cenMax) return a.cenMax < b.cenMax;
                          if (a.fitRow.isNominal != b.fitRow.isNominal) return a.fitRow.isNominal > b.fitRow.isNominal;
                          if (a.fitRow.functionName != b.fitRow.functionName) return a.fitRow.functionName < b.fitRow.functionName;
                          return a.fitRow.parameterName < b.fitRow.parameterName;
                      });

            {
                std::ofstream fitCsv(fitParameterCsvPath);
                if (fitCsv.is_open()) {
                    fitCsv << std::setprecision(12);
                    fitCsv << "centrality_min,centrality_max,function,parameter,parameter_index,value,error,limit_min,limit_max,has_limits,is_fixed,chi2,ndf,chi2_ndf,is_nominal,rejected_by_chi2,rejected_by_lowpt,status\n";
                    for (const auto &row : sortedFitParameterRows) {
                        const auto &fitRow = row.fitRow;
                        fitCsv << row.cenMin << ',' << row.cenMax << ','
                               << fitRow.functionName << ','
                               << fitRow.parameterName << ','
                               << fitRow.parameterIndex << ','
                               << fitRow.value << ','
                               << fitRow.error << ','
                               << fitRow.limitMin << ','
                               << fitRow.limitMax << ','
                               << (fitRow.hasLimits ? 1 : 0) << ','
                               << (fitRow.isFixed ? 1 : 0) << ','
                               << fitRow.chi2 << ','
                               << fitRow.ndf << ','
                               << fitRow.chi2Ndf << ','
                               << (fitRow.isNominal ? 1 : 0) << ','
                               << (fitRow.rejectedByChi2 ? 1 : 0) << ','
                               << (fitRow.rejectedByLowPt ? 1 : 0) << ','
                               << formatFitStatus(fitRow) << '\n';
                    }
                    std::cout << "[Info] Wrote fit-function parameter CSV: " << fitParameterCsvPath << std::endl;
                }
            }

            {
                std::ofstream fitTex(fitParameterTexPath);
                if (fitTex.is_open()) {
                    fitTex << "% Auto-generated by UnifiedTaskRunner from fit_function_parameters.csv.\n";
                    fitTex << "% Do not edit by hand; rerun the workflow instead.\n";
                    fitTex << "\\begin{tabular}{c|ccccc}\n";
                    fitTex << "    \\hline\n";
                    fitTex << "    Centrality (\\%) & Function & Parameter & Value & $\\chi^{2}$ (ndf) & Status \\\\\n";
                    fitTex << "    \\hline\n";
                    for (const auto &row : sortedFitParameterRows) {
                        const auto &fitRow = row.fitRow;
                        fitTex << "    " << formatCentrality(row.cenMin, row.cenMax)
                               << " & " << fitRow.functionName
                               << " & " << formatParameterNameLatex(fitRow.parameterName)
                               << " & " << formatParameterLatex(fitRow.value, fitRow.error)
                               << " & " << formatChi2NdfLatex(fitRow.chi2, fitRow.ndf)
                               << " & " << formatFitStatus(fitRow)
                               << " \\\\\n";
                    }
                    fitTex << "    \\hline\n";
                    fitTex << "\\end{tabular}\n";
                    std::cout << "[Info] Wrote LaTeX table fragment: " << fitParameterTexPath << std::endl;
                }
            }

            {
                std::map<std::pair<double, double>, std::map<std::string, IntegralFitParameterRow>> bgbwRowsByCen;
                for (const auto &row : sortedFitParameterRows) {
                    if (!row.fitRow.isNominal || row.fitRow.functionName != "fBGBW") continue;
                    bgbwRowsByCen[{row.cenMin, row.cenMax}][row.fitRow.parameterName] = row.fitRow;
                }

                std::ofstream bgbwTex(bgbwParameterTexPath);
                if (bgbwTex.is_open()) {
                    bgbwTex << "% Auto-generated by UnifiedTaskRunner from fit_function_parameters.csv.\n";
                    bgbwTex << "% Do not edit by hand; rerun the workflow instead.\n";
                    bgbwTex << "\\begin{tabular}{c|cccc}\n";
                    bgbwTex << "    \\hline\n";
                    bgbwTex << "    Centrality (\\%) & $\\beta$ & $T$ & $n$ & $\\chi^{2}$ (ndf) \\\\\n";
                    bgbwTex << "    \\hline\n";
                    for (const auto &kv : bgbwRowsByCen) {
                        const auto &cen = kv.first;
                        const auto &pars = kv.second;
                        const auto getPar = [&](const std::string &name) {
                            auto it = pars.find(name);
                            if (it == pars.end()) return std::string("--");
                            return formatParameterLatex(it->second.value, it->second.error);
                        };
                        double chi2 = std::numeric_limits<double>::quiet_NaN();
                        int ndf = -1;
                        if (!pars.empty()) {
                            chi2 = pars.begin()->second.chi2;
                            ndf = pars.begin()->second.ndf;
                        }
                        bgbwTex << "    " << formatCentrality(cen.first, cen.second)
                                << " & " << getPar("#beta")
                                << " & " << getPar("T")
                                << " & " << getPar("n")
                                << " & " << formatChi2NdfLatex(chi2, ndf)
                                << " \\\\\n";
                    }
                    bgbwTex << "    \\hline\n";
                    bgbwTex << "\\end{tabular}\n";
                    std::cout << "[Info] Wrote LaTeX table fragment: " << bgbwParameterTexPath << std::endl;
                }
            }
        }

        auto gIntegralSys = std::make_unique<TGraphAsymmErrors>(hIntegralStat->GetNbinsX());
        gIntegralSys->SetName("g_integral_yield_sys");
        gIntegralSys->SetLineColor(kAzure + 2);
        gIntegralSys->SetLineStyle(kDashed);
        gIntegralSys->SetLineWidth(2);
        for (int ib = 1; ib <= hIntegralStat->GetNbinsX(); ++ib) {
            const double x = hIntegralStat->GetXaxis()->GetBinCenter(ib);
            const double y = hIntegralStat->GetBinContent(ib);
            const double ex = 0.5 * hIntegralStat->GetXaxis()->GetBinWidth(ib);
            const double ey = hIntegralSys->GetBinError(ib);
            gIntegralSys->SetPoint(ib - 1, x, y);
            gIntegralSys->SetPointError(ib - 1, ex, ex, ey, ey);
        }

        struct IntegralMultiplicityPoint {
            double mult{0.0};
            double multErr{0.0};
            double yield{0.0};
            double stat{0.0};
            double syst{0.0};
            double cenMin{0.0};
            double cenMax{0.0};
        };
        std::vector<IntegralMultiplicityPoint> integralMultiplicityPoints;
        const bool haveMultiplicityUncertainty =
            runCfg.relatedMultiplicityUncertainty.size() + 1 == runCfg.cenBins.size();
        if (!runCfg.relatedMultiplicityUncertainty.empty() && !haveMultiplicityUncertainty) {
            Warning("UnifiedTaskRunner",
                    "related_multiplicity_uncertainty size (%zu) does not match centrality bin count (%zu); use zero multiplicity x-errors",
                    runCfg.relatedMultiplicityUncertainty.size(),
                    runCfg.cenBins.size() > 0 ? runCfg.cenBins.size() - 1 : 0);
        }
        if (runCfg.relatedMultiplicityCenter.size() + 1 == runCfg.cenBins.size()) {
            for (const auto &row : integralSummaryRows) {
                int cenIdx = -1;
                for (size_t ic = 0; ic + 1 < runCfg.cenBins.size(); ++ic) {
                    if (std::abs(row.cenMin - runCfg.cenBins[ic]) < 1e-6 &&
                        std::abs(row.cenMax - runCfg.cenBins[ic + 1]) < 1e-6) {
                        cenIdx = static_cast<int>(ic);
                        break;
                    }
                }
                if (cenIdx < 0 || static_cast<size_t>(cenIdx) >= runCfg.relatedMultiplicityCenter.size()) continue;
                const double multErr = (haveMultiplicityUncertainty &&
                                        static_cast<size_t>(cenIdx) < runCfg.relatedMultiplicityUncertainty.size())
                                           ? std::max(0.0, runCfg.relatedMultiplicityUncertainty[static_cast<size_t>(cenIdx)])
                                           : 0.0;
                integralMultiplicityPoints.push_back({runCfg.relatedMultiplicityCenter[static_cast<size_t>(cenIdx)],
                                                       multErr,
                                                       row.value,
                                                       row.statErr,
                                                       row.systTotal,
                                                       row.cenMin,
                                                       row.cenMax});
            }
            std::sort(integralMultiplicityPoints.begin(),
                      integralMultiplicityPoints.end(),
                      [](const auto &a, const auto &b) { return a.mult < b.mult; });
        } else if (!runCfg.relatedMultiplicityCenter.empty()) {
            Warning("UnifiedTaskRunner",
                    "related_multiplicity_center size (%zu) does not match centrality bin count (%zu); skip multiplicity summary canvas",
                    runCfg.relatedMultiplicityCenter.size(),
                    runCfg.cenBins.size() > 0 ? runCfg.cenBins.size() - 1 : 0);
        }

        auto cIntegral = std::make_unique<TCanvas>("c_integral_yield_vs_centrality", "", 900, 700);
        cIntegral->SetLeftMargin(0.14);
        cIntegral->SetBottomMargin(0.12);
        cIntegral->SetRightMargin(0.05);
        cIntegral->SetTopMargin(0.06);
        cIntegral->SetTicks(1, 1);
        double yIntMin = std::numeric_limits<double>::infinity();
        double yIntMax = 0.0;
        for (int ib = 1; ib <= hIntegralStat->GetNbinsX(); ++ib) {
            const double y = hIntegralStat->GetBinContent(ib);
            const double e = std::hypot(hIntegralStat->GetBinError(ib), hIntegralSys->GetBinError(ib));
            if (y <= 0.0) continue;
            yIntMin = std::min(yIntMin, std::max(1e-20, y - e));
            yIntMax = std::max(yIntMax, y + e);
        }
        if (!std::isfinite(yIntMin)) yIntMin = 0.0;
        if (!(yIntMax > yIntMin)) yIntMax = yIntMin + 1e-12;
        hIntegralStat->GetYaxis()->SetRangeUser(std::max(0.0, yIntMin * 0.75), yIntMax * 1.35);
        hIntegralStat->SetTitle("");
        hIntegralStat->SetMarkerStyle(20);
        hIntegralStat->SetMarkerColor(kBlack);
        hIntegralStat->SetLineColor(kBlack);
        hIntegralStat->Draw("E1 X0");
        for (int ib = 1; ib <= hIntegralStat->GetNbinsX(); ++ib) {
            const double x1 = hIntegralStat->GetXaxis()->GetBinLowEdge(ib);
            const double x2 = hIntegralStat->GetXaxis()->GetBinUpEdge(ib);
            const double y = hIntegralStat->GetBinContent(ib);
            const double ey = hIntegralSys->GetBinError(ib);
            if (!std::isfinite(y) || !std::isfinite(ey) || ey <= 0.0) continue;
            TBox box(x1, std::max(0.0, y - ey), x2, y + ey);
            box.SetFillStyle(0);
            box.SetLineColor(kAzure + 2);
            box.SetLineStyle(kDashed);
            box.SetLineWidth(2);
            box.DrawClone("l");
        }
        hIntegralStat->Draw("E1 X0 SAME");
        {
            TLegend leg(0.56, 0.74, 0.90, 0.90);
            leg.SetBorderSize(0);
            leg.SetFillStyle(0);
            leg.SetTextFont(42);
            leg.SetTextSize(0.035);
            leg.AddEntry(hIntegralStat.get(), "Integrated yield (stat.)", "lep");
            leg.AddEntry(gIntegralSys.get(), "Total syst.", "l");
            leg.DrawClone();
        }
        {
            TPaveText text(0.16, 0.64, 0.56, 0.90, "NDC");
            text.SetBorderSize(0);
            text.SetFillStyle(0);
            text.SetTextAlign(12);
            text.SetTextFont(42);
            text.SetTextSize(0.035);
            if (runCfg.plotLabels.usePerformance && !runCfg.plotLabels.performanceLabel.empty()) {
                text.AddText(runCfg.plotLabels.performanceLabel.c_str());
            }
            if (!runCfg.plotLabels.collisionSystem.empty() || !runCfg.plotLabels.collisionEnergy.empty()) {
                text.AddText((runCfg.plotLabels.collisionSystem + " " + runCfg.plotLabels.collisionEnergy).c_str());
            }
            if (!runCfg.plotLabels.period.empty() || !runCfg.plotLabels.periodMark.empty()) {
                text.AddText((runCfg.plotLabels.period + " " + runCfg.plotLabels.periodMark).c_str());
            }
            const std::string decay = BuildDecayString(runCfg.isMatter);
            if (!decay.empty()) {
                text.AddText(decay.c_str());
            }
            text.DrawClone();
        }

        std::unique_ptr<TGraphAsymmErrors> gIntegralMultiplicityStat;
        std::unique_ptr<TGraphAsymmErrors> gIntegralMultiplicitySys;
        std::unique_ptr<TCanvas> cIntegralMultiplicity;
        std::unique_ptr<TH2D> hFrameMult;
        if (!integralMultiplicityPoints.empty()) {
            const int nMult = static_cast<int>(integralMultiplicityPoints.size());
            gIntegralMultiplicityStat = std::make_unique<TGraphAsymmErrors>(nMult);
            gIntegralMultiplicitySys = std::make_unique<TGraphAsymmErrors>(nMult);
            gIntegralMultiplicityStat->SetName("g_integral_yield_vs_multiplicity_stat");
            gIntegralMultiplicitySys->SetName("g_integral_yield_vs_multiplicity_sys");
            gIntegralMultiplicityStat->SetMarkerStyle(20);
            gIntegralMultiplicityStat->SetMarkerColor(kBlack);
            gIntegralMultiplicityStat->SetLineColor(kBlack);
            gIntegralMultiplicitySys->SetLineColor(kAzure + 2);
            gIntegralMultiplicitySys->SetLineStyle(kDashed);
            gIntegralMultiplicitySys->SetLineWidth(2);

            double multMin = std::numeric_limits<double>::infinity();
            double multMax = 0.0;
            double yMultMin = std::numeric_limits<double>::infinity();
            double yMultMax = 0.0;
            for (int ip = 0; ip < nMult; ++ip) {
                const auto &p = integralMultiplicityPoints[static_cast<size_t>(ip)];
                gIntegralMultiplicityStat->SetPoint(ip, p.mult, p.yield);
                gIntegralMultiplicityStat->SetPointError(ip, p.multErr, p.multErr, p.stat, p.stat);
                gIntegralMultiplicitySys->SetPoint(ip, p.mult, p.yield);
                gIntegralMultiplicitySys->SetPointError(ip, p.multErr, p.multErr, p.syst, p.syst);
                multMin = std::min(multMin, std::max(1e-12, p.mult - p.multErr));
                multMax = std::max(multMax, p.mult + p.multErr);
                const double e = std::hypot(p.stat, p.syst);
                if (p.yield > 0.0) yMultMin = std::min(yMultMin, std::max(1e-20, p.yield - e));
                yMultMax = std::max(yMultMax, p.yield + e);
            }
            if (!std::isfinite(multMin) || !(multMax > multMin)) {
                multMin = 1e-3;
                multMax = std::max(1.0, multMax);
            }
            if (!std::isfinite(yMultMin)) yMultMin = 1e-20;
            if (!(yMultMax > yMultMin)) yMultMax = yMultMin + 1e-12;
            const double xMinFrame = std::max(1e-12, multMin / 1.6);
            const double xMaxFrame = multMax * 1.6;
            const double yMinFrame = std::max(1e-20, yMultMin / 2.2);
            const double yMaxFrame = yMultMax * 2.2;

            cIntegralMultiplicity = std::make_unique<TCanvas>("c_integral_yield_vs_multiplicity", "", 900, 700);
            cIntegralMultiplicity->SetLeftMargin(0.14);
            cIntegralMultiplicity->SetBottomMargin(0.12);
            cIntegralMultiplicity->SetRightMargin(0.05);
            cIntegralMultiplicity->SetTopMargin(0.06);
            cIntegralMultiplicity->SetTicks(1, 1);
            cIntegralMultiplicity->SetLogx();
            cIntegralMultiplicity->SetLogy();
            hFrameMult = std::make_unique<TH2D>("h_frame_integral_yield_vs_multiplicity",
                                                ";#LTd#it{N}_{ch}/d#eta#GT;Integrated yield",
                                                100,
                                                xMinFrame,
                                                xMaxFrame,
                                                100,
                                                yMinFrame,
                                                yMaxFrame);
            hFrameMult->SetDirectory(nullptr);
            hFrameMult->SetStats(false);
            hFrameMult->GetXaxis()->SetMoreLogLabels(true);
            hFrameMult->GetXaxis()->SetNoExponent(false);
            hFrameMult->GetXaxis()->SetTitleSize(0.045);
            hFrameMult->GetXaxis()->SetLabelSize(0.038);
            hFrameMult->GetXaxis()->SetTitleOffset(1.15);
            hFrameMult->GetXaxis()->CenterTitle(true);
            hFrameMult->GetYaxis()->SetMoreLogLabels(true);
            hFrameMult->GetYaxis()->SetNoExponent(false);
            hFrameMult->GetYaxis()->SetTitleSize(0.045);
            hFrameMult->GetYaxis()->SetLabelSize(0.038);
            hFrameMult->GetYaxis()->SetTitleOffset(1.35);
            hFrameMult->GetYaxis()->CenterTitle(true);
            hFrameMult->Draw("AXIS");
            for (const auto &p : integralMultiplicityPoints) {
                if (!std::isfinite(p.yield) || !std::isfinite(p.syst) || p.syst <= 0.0) continue;
                const double halfWidth = std::max(0.0, p.multErr);
                TBox box(std::max(1e-12, p.mult - halfWidth),
                         std::max(1e-20, p.yield - p.syst),
                         p.mult + halfWidth,
                         p.yield + p.syst);
                box.SetFillStyle(0);
                box.SetLineColor(kAzure + 2);
                box.SetLineStyle(kDashed);
                box.SetLineWidth(2);
                box.DrawClone("l");
            }
            gIntegralMultiplicitySys->Draw("[] SAME");
            gIntegralMultiplicityStat->Draw("P SAME");
            {
                TLegend leg(0.62, 0.78, 0.90, 0.91);
                leg.SetBorderSize(0);
                leg.SetFillStyle(0);
                leg.SetTextFont(42);
                leg.SetTextSize(0.035);
                leg.AddEntry(gIntegralMultiplicityStat.get(), "Integrated yield (stat.)", "lep");
                leg.AddEntry(gIntegralMultiplicitySys.get(), "Total syst.", "l");
                leg.DrawClone();
            }
            {
                TPaveText text(0.16, 0.66, 0.54, 0.90, "NDC");
                text.SetBorderSize(0);
                text.SetFillStyle(0);
                text.SetTextAlign(12);
                text.SetTextFont(42);
                text.SetTextSize(0.032);
                if (runCfg.plotLabels.usePerformance && !runCfg.plotLabels.performanceLabel.empty()) {
                    text.AddText(runCfg.plotLabels.performanceLabel.c_str());
                }
                if (!runCfg.plotLabels.collisionSystem.empty() || !runCfg.plotLabels.collisionEnergy.empty()) {
                    text.AddText((runCfg.plotLabels.collisionSystem + " " + runCfg.plotLabels.collisionEnergy).c_str());
                }
                if (!runCfg.plotLabels.period.empty() || !runCfg.plotLabels.periodMark.empty()) {
                    std::string periodText = runCfg.plotLabels.period + " " + runCfg.plotLabels.periodMark;
                    if (periodText.find("LHC23_PbPb_pass5_LHC24ar_pass3_LHC25_PbPb_pass1") != std::string::npos) {
                        text.AddText("LHC23 pass5 + LHC24ar pass3");
                        periodText = "LHC25 pass1";
                        if ((runCfg.plotLabels.period + runCfg.plotLabels.periodMark).find("ForARC") != std::string::npos) {
                            periodText += " ForARC";
                        }
                    }
                    text.AddText(periodText.c_str());
                }
                const std::string decay = BuildDecayString(runCfg.isMatter);
                if (!decay.empty()) {
                    text.AddText(decay.c_str());
                }
                text.DrawClone();
            }
        }

        auto cSysFrac = std::make_unique<TCanvas>("c_integral_syst_fraction_summary", "", 900, 700);
        cSysFrac->SetLeftMargin(0.12);
        cSysFrac->SetBottomMargin(0.14);
        hSystFractionSummary->SetFillColor(kOrange - 3);
        hSystFractionSummary->SetLineColor(kBlack);
        hSystFractionSummary->Draw("HIST");

        auto cSysFracVsCen = std::make_unique<TCanvas>("c_integral_syst_fraction_vs_centrality", "", 900, 700);
        cSysFracVsCen->SetLeftMargin(0.12);
        cSysFracVsCen->SetBottomMargin(0.12);
        double yFracMax = 0.0;
        for (const auto &hFrac : hSystFractionVsCen) {
            if (hFrac) yFracMax = std::max(yFracMax, hFrac->GetMaximum());
        }
        if (yFracMax <= 0.0) yFracMax = 1.0;
        hSystFractionVsCen.back()->GetYaxis()->SetRangeUser(0.0, yFracMax * 1.25);
        hSystFractionVsCen.back()->Draw("HIST");
        for (size_t i = 0; i + 1 < hSystFractionVsCen.size(); ++i) {
            hSystFractionVsCen[i]->Draw("HIST SAME");
        }
        hSystFractionVsCen.back()->Draw("HIST SAME");
        {
            TLegend leg(0.56, 0.58, 0.90, 0.90);
            leg.SetBorderSize(0);
            leg.SetFillStyle(0);
            for (size_t i = 0; i < hSystFractionVsCen.size(); ++i) {
                leg.AddEntry(hSystFractionVsCen[i].get(),
                             (systNames[i] + (i == hSystFractionVsCen.size() - 1 ? " (quadrature)" : "")).c_str(),
                             "l");
            }
            leg.DrawClone();
        }

        TDirectory *summaryDir = fout.GetDirectory("summary");
        if (!summaryDir) summaryDir = fout.mkdir("summary");
        if (summaryDir) {
            TDirectory *intDir = summaryDir->GetDirectory("integral_yield");
            if (!intDir) intDir = summaryDir->mkdir("integral_yield");
            if (intDir) {
                intDir->cd();
                hIntegralStat->Write("h_integral_yield_stat", TObject::kOverwrite);
                hIntegralSys->Write("h_integral_yield_sys", TObject::kOverwrite);
                hIntegralSysRatio->Write("h_integral_yield_sys_ratio", TObject::kOverwrite);
                hSystFractionSummary->Write("h_integral_syst_fraction_summary", TObject::kOverwrite);
                for (size_t i = 0; i < hSystFractionVsCen.size(); ++i) {
                    if (hSystFractionVsCen[i]) {
                        hSystFractionVsCen[i]->Write(("h_integral_syst_fraction_vs_centrality_" + systNames[i]).c_str(), TObject::kOverwrite);
                    }
                }
                gIntegralSys->Write("g_integral_yield_sys", TObject::kOverwrite);
                if (gIntegralMultiplicityStat) {
                    gIntegralMultiplicityStat->Write("g_integral_yield_vs_multiplicity_stat", TObject::kOverwrite);
                }
                if (gIntegralMultiplicitySys) {
                    gIntegralMultiplicitySys->Write("g_integral_yield_vs_multiplicity_sys", TObject::kOverwrite);
                }
                cIntegral->Write("c_integral_yield_vs_centrality", TObject::kOverwrite);
                if (cIntegralMultiplicity) {
                    cIntegralMultiplicity->Write("c_integral_yield_vs_multiplicity", TObject::kOverwrite);
                }
                cSysFrac->Write("c_integral_syst_fraction_summary", TObject::kOverwrite);
                cSysFracVsCen->Write("c_integral_syst_fraction_vs_centrality", TObject::kOverwrite);
            }
        }
    }

    WriteAdditionalSpectrumSummaries(context, state);
}

} // namespace
} // namespace UnifiedAnalysis
