#pragma once

#include "SelectionTrials.h"
#include "Corrections.h"
#include "ObjectNames.h"

namespace UnifiedAnalysis { namespace {

SysBinArtifacts RunSystematicsForBin(const RunConfig &runCfg,
                                     const GroupContext &group,
                                     const BinPlanItem &item,
                                     const std::unordered_map<std::string, std::shared_ptr<ROOT::RDataFrame>> &rdfCache,
                                     double stdCorr,
                                     double stdCorrErr,
                                     double acc,
                                     double abso,
                                     double eventLoss,
                                     double signalLoss,
                                     double nEvents,
                                     int histBin,
                                     std::ofstream *trailLog,
                                     const std::map<std::string, std::vector<double>> *absoVecByFile = nullptr,
                                     bool enableAbsorptionSystematic = true) {
    SysBinArtifacts out;
    out.subBinName = MakeSysSubBinName(runCfg.mode, item);

    const auto wp = GetWorkingPointForItem(runCfg.mode, runCfg.wpFile, item);
    const double wpScore = wp.found ? wp.score : 0.0;
    const double wpEff = wp.found ? wp.eff : 1.0;

    const std::string scoreArrPath = runCfg.scoreEffDir.empty()
        ? std::string()
        : (runCfg.scoreEffDir + "/score_efficiency_array_" + item.label + runCfg.matterSuffix + ".txt");
    const auto scoreEffArray = LoadScoreEfficiencyArray(scoreArrPath);
    auto bdtCandidates = BuildBdtCandidates(wpScore, wpEff, runCfg.systBdtScoreNPoints, scoreEffArray);
    if (bdtCandidates.empty()) bdtCandidates.push_back({wpScore, wpEff});

    const std::vector<std::string> bkgFuncs = runCfg.systBkgFuncs.empty()
        ? std::vector<std::string>{runCfg.bkgFunc}
        : runCfg.systBkgFuncs;
    const std::vector<std::string> sigFuncs = runCfg.systSigFuncs.empty()
        ? std::vector<std::string>{runCfg.sigFunc}
        : runCfg.systSigFuncs;

    auto combos = BuildTrailCombos(bdtCandidates.size(), bkgFuncs.size(), sigFuncs.size());
    std::mt19937 rng(static_cast<unsigned>(runCfg.randomSeed + histBin));
    std::shuffle(combos.begin(), combos.end(), rng);
    const size_t nUse = std::min(combos.size(), static_cast<size_t>(std::max(1, runCfg.systNtrails)));

    const int nBinsCorrDist = std::max(10, runCfg.nBinsForFit);
    out.hCorrDist = std::make_unique<TH1D>(("h_corr_syst_" + item.label).c_str(), ";Corrected counts;Entries", nBinsCorrDist,
                                           stdCorr - 5.0 * std::max(1e-12, stdCorrErr),
                                           stdCorr + 5.0 * std::max(1e-12, stdCorrErr));
    out.hCorrDist->SetDirectory(nullptr);
    out.hCorrDist->SetStats(false);
    const std::string simpleBinTitle = BuildSimpleBinTitle(item);
    out.hCorrDist->SetTitle((simpleBinTitle + ";Corrected counts;Entries").c_str());
    out.hTrailBdtEff = std::make_unique<TH1D>(("h_trail_bdt_eff_" + item.label).c_str(), ";trail index;BDT efficiency", static_cast<int>(nUse), 0.5, static_cast<double>(nUse) + 0.5);
    out.hTrailBdtEff->SetDirectory(nullptr);
    out.hTrailBdtEff->SetStats(false);
    out.hTrailBdtEff->SetTitle((simpleBinTitle + ";trail index;BDT efficiency").c_str());
    out.corrValuesByTrial.assign(nUse, std::numeric_limits<double>::quiet_NaN());
    out.acceptedCorrValuesByTrial.assign(nUse, std::numeric_limits<double>::quiet_NaN());
    out.trialVariationKeys.resize(nUse);

    auto itData = rdfCache.find(runCfg.dataTree + "@" + item.snapshotDataPath);
    auto itMc = rdfCache.find(runCfg.mcTree + "@" + item.snapshotMcPath);
    if (itData == rdfCache.end() || itMc == rdfCache.end()) {
        return out;
    }

    std::vector<std::string> selParts;
    if (!runCfg.centralitySelection.empty()) selParts.push_back(runCfg.centralitySelection);
    if (!runCfg.additionalDataSelectionGeneral.empty()) selParts.push_back(runCfg.additionalDataSelectionGeneral);
    if (!runCfg.additionalDataSelection.empty()) selParts.push_back(runCfg.additionalDataSelection);
    if (!item.topologySelection.empty()) selParts.push_back(item.topologySelection);
    if (runCfg.isMatter == "matter") selParts.push_back("fIsMatter > 0");
    else if (runCfg.isMatter == "antimatter") selParts.push_back("fIsMatter <= 0");
    std::string dataSelectionExpr;
    if (!selParts.empty()) {
        std::ostringstream expr;
        for (size_t j = 0; j < selParts.size(); ++j) {
            if (j) expr << " && ";
            expr << "(" << selParts[j] << ")";
        }
        dataSelectionExpr = expr.str();
    }

    std::vector<ROOT::RDF::RResultPtr<std::vector<double>>> dataMassCache;
    dataMassCache.reserve(bdtCandidates.size());
    for (const auto &cand : bdtCandidates) {
        std::ostringstream bdtCutExpr;
        bdtCutExpr << "model_output > " << cand.score;
        if (dataSelectionExpr.empty()) {
            dataMassCache.emplace_back(itData->second->Filter(bdtCutExpr.str()).Take<double>("fMassH3L"));
        } else {
            dataMassCache.emplace_back(itData->second->Filter(dataSelectionExpr).Filter(bdtCutExpr.str()).Take<double>("fMassH3L"));
        }
    }
    std::string mcMassSel = "fMassH3L>2.95 && fMassH3L<3.02";
    if (runCfg.isMatter == "matter") mcMassSel += " && fIsMatter > 0";
    else if (runCfg.isMatter == "antimatter") mcMassSel += " && fIsMatter <= 0";
    auto mcMass = itMc->second->Filter(mcMassSel).Take<double>("fMassH3L");

    auto isHigherOrderPolynomial = [](const std::string &name) {
        return name == "pol2" || name == "pol3" || name == "pol4";
    };
    auto hasCleanSidebands = [](const std::vector<double> &masses,
                                const GeneralHelper::MassFitConfig &fitCfg) {
        int nSignalWindow = 0;
        int nSideband = 0;
        constexpr double signalLow = 2.985;
        constexpr double signalHigh = 2.997;
        for (double m : masses) {
            if (m < fitCfg.massMin || m > fitCfg.massMax) continue;
            if (m >= signalLow && m <= signalHigh) {
                ++nSignalWindow;
            } else {
                ++nSideband;
            }
        }
        if (nSignalWindow < 3) return false;
        return nSideband <= 5 ||
               static_cast<double>(nSideband) / static_cast<double>(std::max(1, nSignalWindow)) < 0.25;
    };

    for (size_t i = 0; i < nUse; ++i) {
        const auto [ibdt, ibkg, isig] = combos[i];
        const auto &trialDataMasses = *dataMassCache[ibdt];
        const std::string requestedBkgFunc = bkgFuncs[ibkg];
        std::string trialBkgFunc = bkgFuncs[ibkg];
        if (isHigherOrderPolynomial(trialBkgFunc) && hasCleanSidebands(trialDataMasses, runCfg.fitCfg)) {
            trialBkgFunc = "pol1";
        }

        GeneralHelper::MassFitResult trialFit;
        try {
            trialFit = GeneralHelper::FitMassSpectrum(trialDataMasses, *mcMass, runCfg.fitCfg, trialBkgFunc, sigFuncs[isig]);
            if (!std::isfinite(trialFit.chi2Data) && trialBkgFunc != "pol1" && isHigherOrderPolynomial(bkgFuncs[ibkg])) {
                trialBkgFunc = "pol1";
                trialFit = GeneralHelper::FitMassSpectrum(trialDataMasses, *mcMass, runCfg.fitCfg, trialBkgFunc, sigFuncs[isig]);
            }
        } catch (const GeneralHelper::MassFitNumericalError &ex) {
            // Keep the original trial slot/key; failed numerical fits stay NaN
            // in the already allocated paired-trial arrays and are never fabricated.
            out.trialVariationKeys[i] = std::to_string(ibdt) + "|" + requestedBkgFunc + "|" +
                                        trialBkgFunc + "|" + sigFuncs[isig];
            std::cerr << "[Warn] MassFitNumericalFailure: bin=" << item.label
                      << " trial_index=" << i << " trial_number=" << (i + 1)
                      << " bdt_eff=" << bdtCandidates[ibdt].efficiency
                      << " bdt_score=" << bdtCandidates[ibdt].score
                      << " requested_background=" << requestedBkgFunc
                      << " fitted_background=" << trialBkgFunc
                      << " signal_model=" << sigFuncs[isig]
                      << " reason=" << ex.what() << std::endl;
            if (trailLog && trailLog->is_open()) {
                // Preserve the existing CSV schema. NaN is an explicit failed
                // fit, including its statistical error; pass=0 is a status only.
                (*trailLog) << (i + 1) << ',' << group.dirName << ',' << item.label << ','
                            << bdtCandidates[ibdt].score << ',' << bdtCandidates[ibdt].efficiency << ','
                            << trialBkgFunc << ',' << sigFuncs[isig]
                            << ",nan,nan,nan,nan,nan,nan,0\n";
            }
            continue;
        } catch (const std::exception &) {
            continue;
        }

        out.trialVariationKeys[i] = std::to_string(ibdt) + "|" + requestedBkgFunc + "|" +
                                    trialBkgFunc + "|" + sigFuncs[isig];

        const int barLen = 20;
        const int filled = static_cast<int>(std::round(static_cast<double>(i + 1) / static_cast<double>(nUse) * barLen));
        std::string bar(static_cast<size_t>(std::max(0, filled)), '<');
        std::cout << "\r[Info] Bin " << item.label << " trails " << (i + 1) << "/" << nUse << " " << bar << std::flush;

        const auto corrRes = ComputeCorrectedCounts(
            runCfg.mode,
            item,
            trialFit,
            acc,
            abso,
            bdtCandidates[ibdt].efficiency,
            eventLoss,
            1.0,
            signalLoss,
            nEvents,
            runCfg.branchingRatio,
            runCfg.deltaRap,
            runCfg.isMatter,
            runCfg.addAbsorptionCorrectionPtCt);
        const double corr = corrRes.value;
        if (std::isfinite(corr) && i < out.corrValuesByTrial.size()) {
            out.corrValuesByTrial[i] = corr;
        }

        const double corrErr = corrRes.error;
        if (out.hTrailBdtEff) out.hTrailBdtEff->SetBinContent(static_cast<int>(i + 1), bdtCandidates[ibdt].efficiency);

        if (trialFit.frame) {
            const std::string frameName = "trail_frame_" + item.label + "_" + std::to_string(i);
            auto *cloned = dynamic_cast<RooPlot *>(trialFit.frame->Clone(frameName.c_str()));
            if (cloned) out.trailFrames.emplace_back(cloned);
        }

        const bool pass = std::isfinite(corr) &&
                          std::isfinite(trialFit.chi2Data) &&
                          trialFit.chi2Data < runCfg.systThrChi2Ndf;
        if (pass) {
            if (out.hCorrDist) out.hCorrDist->Fill(corr);
            out.acceptedCorrValues.push_back(corr);
            if (i < out.acceptedCorrValuesByTrial.size()) {
                out.acceptedCorrValuesByTrial[i] = corr;
            }
        }

        if (trailLog && trailLog->is_open()) {
            (*trailLog)
                << (i + 1) << ','
                << group.dirName << ','
                << item.label << ','
                << bdtCandidates[ibdt].score << ','
                << bdtCandidates[ibdt].efficiency << ','
                << trialBkgFunc << ','
                << sigFuncs[isig] << ','
                << trialFit.chi2Data << ','
                << trialFit.significance << ','
                << trialFit.signal << ','
                << trialFit.signalErr << ','
                << corr << ','
                << corrErr << ','
                << (pass ? 1 : 0)
                << '\n';
        }
    }
    std::cout << std::endl;
    out.selectionRms = (out.hCorrDist && out.hCorrDist->GetEntries() > 2) ? out.hCorrDist->GetRMS() : 0.0;
    if (out.hCorrDist) {
        const std::string cName = "c_corr_syst_" + item.label;
        out.cCorrDist = MakeSystematicsCorrDistCanvas(cName,
                                                      out.hCorrDist.get(),
                                                      stdCorr,
                                                      stdCorrErr,
                                                      item.cenMin,
                                                      item.cenMax,
                                                      simpleBinTitle,
                                                      runCfg.perPtBinGaussFitMaxChi2Ndf,
                                                      &out.selectionRms);
    }

    if (!enableAbsorptionSystematic) {
        out.hCorrVsAbso = std::make_unique<TH1D>(("h_corr_vs_abso_" + item.label).c_str(),
                                                 ";n x #sigma_{He3};Corrected counts",
                                                 1,
                                                 0.5,
                                                 1.5);
        out.hCorrVsAbso->SetDirectory(nullptr);
        out.hCorrVsAbso->SetStats(false);
        out.hCorrVsAbso->SetTitle((simpleBinTitle + ";n x #sigma_{He3};Corrected counts").c_str());
        out.hCorrVsAbso->GetXaxis()->SetBinLabel(1, "disabled");
        out.hCorrVsAbso->SetBinContent(1, stdCorr);
        out.absorptionRms = 0.0;
        return out;
    }

    std::vector<std::string> absoFiles = runCfg.systAbsorptionFiles;
    if (absoFiles.empty() && !runCfg.mcFileForAbsorption.empty()) {
        absoFiles.push_back(runCfg.mcFileForAbsorption);
    }
    if (!runCfg.mcFileForAbsorption.empty() &&
        std::find(absoFiles.begin(), absoFiles.end(), runCfg.mcFileForAbsorption) == absoFiles.end()) {
        absoFiles.push_back(runCfg.mcFileForAbsorption);
    }

    out.hCorrVsAbso = std::make_unique<TH1D>(("h_corr_vs_abso_" + item.label).c_str(), ";n x #sigma_{He3};Corrected counts", static_cast<int>(absoFiles.size()), 0.5, static_cast<double>(absoFiles.size()) + 0.5);
    out.hCorrVsAbso->SetDirectory(nullptr);
    out.hCorrVsAbso->SetStats(false);
    out.hCorrVsAbso->SetTitle((simpleBinTitle + ";n x #sigma_{He3};Corrected counts").c_str());
    std::vector<double> corrVariants;
    for (size_t iabso = 0; iabso < absoFiles.size(); ++iabso) {
        const auto &absoFile = absoFiles[iabso];
        const std::vector<double> *absoVec = nullptr;
        if (absoVecByFile) {
            auto it = absoVecByFile->find(absoFile);
            if (it != absoVecByFile->end()) absoVec = &it->second;
        }
        const int binx = static_cast<int>(iabso + 1);
        std::string label = (iabso < runCfg.systAbsorptionFileLabels.size() && !runCfg.systAbsorptionFileLabels[iabso].empty())
            ? runCfg.systAbsorptionFileLabels[iabso]
            : ("var" + std::to_string(iabso));
        out.hCorrVsAbso->GetXaxis()->SetBinLabel(binx, label.c_str());
        if (!absoVec || static_cast<size_t>(histBin - 1) >= absoVec->size()) continue;
        const double absoVar = (*absoVec)[static_cast<size_t>(histBin - 1)];
        if (absoVar <= 0.0 || abso <= 0.0) continue;
        const double corrVar = stdCorr * (abso / absoVar);
        out.hCorrVsAbso->SetBinContent(binx, corrVar);
        corrVariants.push_back(corrVar);
    }
    if (!corrVariants.empty()) {
        const auto mm = std::minmax_element(corrVariants.begin(), corrVariants.end());
        out.absorptionRms = std::max(0.0, runCfg.absorptionLength) * (*mm.second - *mm.first);
    }

    if (out.hCorrVsAbso) {
        const std::string cName = "c_absorption_source_" + item.label;
        out.cCorrVsAbso = std::make_unique<TCanvas>(cName.c_str(), cName.c_str(), 960, 720);
        out.cCorrVsAbso->SetTitle(simpleBinTitle.c_str());
        out.cCorrVsAbso->cd();
        out.cCorrVsAbso->SetLeftMargin(0.14);
        out.cCorrVsAbso->SetBottomMargin(0.18);
        out.cCorrVsAbso->SetRightMargin(0.05);
        out.cCorrVsAbso->SetTopMargin(0.08);
        out.cCorrVsAbso->SetTicks(1, 1);

        out.hCorrVsAbso->SetLineWidth(2);
        out.hCorrVsAbso->SetLineColor(kBlue + 1);
        out.hCorrVsAbso->GetXaxis()->LabelsOption("v");
        out.hCorrVsAbso->GetXaxis()->SetLabelSize(0.04);
        out.hCorrVsAbso->GetYaxis()->SetTitleOffset(1.35);
        out.hCorrVsAbso->Draw("HIST");

        out.cCorrVsAbso->Modified();
        out.cCorrVsAbso->Update();
    }
    return out;
}

} // namespace
} // namespace UnifiedAnalysis
