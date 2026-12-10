#pragma once

#include "Dependencies.h"
#include "RunState.h"
#include "Corrections.h"
#include "RootOutput.h"
#include "PostFits.h"
#include "PerBinSystematics.h"

namespace UnifiedAnalysis { namespace {

void ProcessSpectrumGroup(const GroupContext &group,
                          const SpectrumRunContext &context,
                          SpectrumRunState &state) {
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

    const auto edges = BuildAxisEdges(modeName, group.items);
    if (edges.size() < 2) return;

    double rawSumGroup = 0.0;
    double rawSumGroupErr2 = 0.0;

    const bool useCtAxis = (modeName == "ct_single" || modeName == "pt_ct" || modeName == "rad_ct");
    auto hRaw = std::make_unique<TH1D>("h_raw_counts", useCtAxis ? ";ct;N_{raw}" : ";p_{T};N_{raw}",
                                       static_cast<int>(edges.size() - 1), edges.data());
    auto hCorr = std::make_unique<TH1D>("h_corrected_counts", useCtAxis ? ";ct;N_{corr}" : ";p_{T};N_{corr}",
                                        static_cast<int>(edges.size() - 1), edges.data());
    auto hBdtEff = std::make_unique<TH1D>("h_bdt_efficiency", useCtAxis ? ";ct;BDT eff" : ";p_{T};BDT eff",
                                          static_cast<int>(edges.size() - 1), edges.data());
    auto hAcc = std::make_unique<TH1D>("h_acceptance", useCtAxis ? ";ct;Accptance #times efficency" : ";p_{T};Accptance #times efficency",
                       static_cast<int>(edges.size() - 1), edges.data());
    auto hAbso = std::make_unique<TH1D>("h_absorption", useCtAxis ? ";ct;#epsilon_{abso}" : ";p_{T};#epsilon_{abso}",
                        static_cast<int>(edges.size() - 1), edges.data());
    auto hEventLoss = std::make_unique<TH1D>("h_event_loss", useCtAxis ? ";ct;Event loss / event splitting" : ";p_{T};Event loss / event splitting",
                static_cast<int>(edges.size() - 1), edges.data());
    auto hEventSplitting = std::make_unique<TH1D>("h_event_splitting", useCtAxis ? ";ct;Event splitting" : ";p_{T};Event splitting",
                static_cast<int>(edges.size() - 1), edges.data());
    auto hSignalLoss = std::make_unique<TH1D>("h_signal_loss", useCtAxis ? ";ct;Signal loss correction" : ";p_{T};Signal loss correction",
                static_cast<int>(edges.size() - 1), edges.data());
    auto hFitSigma = std::make_unique<TH1D>("h_fit_sigma", useCtAxis ? ";ct;#sigma_{fit}" : ";p_{T};#sigma_{fit}",
                 static_cast<int>(edges.size() - 1), edges.data());
    auto hFitMean = std::make_unique<TH1D>("h_fit_mean", useCtAxis ? ";ct;#mu_{fit}" : ";p_{T};#mu_{fit}",
                static_cast<int>(edges.size() - 1), edges.data());
    auto hFitChi2 = std::make_unique<TH1D>("h_fit_chi2ndf", useCtAxis ? ";ct;#chi^{2}/ndf" : ";p_{T};#chi^{2}/ndf",
                static_cast<int>(edges.size() - 1), edges.data());
    auto hSysSelection = std::make_unique<TH1D>("h_sys_selection", useCtAxis ? ";ct;#sigma_{syst}^{selection}" : ";p_{T};#sigma_{syst}^{selection}",
                           static_cast<int>(edges.size() - 1), edges.data());
    auto hSysAbsorption = std::make_unique<TH1D>("h_sys_absorption", useCtAxis ? ";ct;#sigma_{syst}^{abso}" : ";p_{T};#sigma_{syst}^{abso}",
                        static_cast<int>(edges.size() - 1), edges.data());
    auto hSysBranching = std::make_unique<TH1D>("h_sys_branching_ratio", useCtAxis ? ";ct;#sigma_{syst}^{BR}" : ";p_{T};#sigma_{syst}^{BR}",
                static_cast<int>(edges.size() - 1), edges.data());
    auto hSysTotal = std::make_unique<TH1D>("h_sys_total", useCtAxis ? ";ct;#sigma_{syst}^{total}" : ";p_{T};#sigma_{syst}^{total}",
                         static_cast<int>(edges.size() - 1), edges.data());
    const std::string groupBinTitle = BuildSimpleGroupTitle(group.items, group.key);
    hRaw->SetTitle((groupBinTitle + (useCtAxis ? ";ct;N_{raw}" : ";p_{T};N_{raw}")).c_str());
    hCorr->SetTitle((groupBinTitle + (useCtAxis ? ";ct;N_{corr}" : ";p_{T};N_{corr}")).c_str());
    hBdtEff->SetTitle((groupBinTitle + (useCtAxis ? ";ct;BDT eff" : ";p_{T};BDT eff")).c_str());
    hAcc->SetTitle((groupBinTitle + (useCtAxis ? ";ct;Accptance #times efficency" : ";p_{T};Accptance #times efficency")).c_str());
    hAbso->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#epsilon_{abso}" : ";p_{T};#epsilon_{abso}")).c_str());
    hEventLoss->SetTitle((groupBinTitle + (useCtAxis ? ";ct;Event loss / event splitting" : ";p_{T};Event loss / event splitting")).c_str());
    hEventSplitting->SetTitle((groupBinTitle + (useCtAxis ? ";ct;Event splitting" : ";p_{T};Event splitting")).c_str());
    hSignalLoss->SetTitle((groupBinTitle + (useCtAxis ? ";ct;Signal loss correction" : ";p_{T};Signal loss correction")).c_str());
    hFitSigma->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#sigma_{fit}" : ";p_{T};#sigma_{fit}")).c_str());
    hFitMean->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#mu_{fit}" : ";p_{T};#mu_{fit}")).c_str());
    hFitChi2->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#chi^{2}/ndf" : ";p_{T};#chi^{2}/ndf")).c_str());
    hSysSelection->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#sigma_{syst}^{selection}" : ";p_{T};#sigma_{syst}^{selection}")).c_str());
    hSysAbsorption->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#sigma_{syst}^{abso}" : ";p_{T};#sigma_{syst}^{abso}")).c_str());
    hSysBranching->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#sigma_{syst}^{BR}" : ";p_{T};#sigma_{syst}^{BR}")).c_str());
    hSysTotal->SetTitle((groupBinTitle + (useCtAxis ? ";ct;#sigma_{syst}^{total}" : ";p_{T};#sigma_{syst}^{total}")).c_str());
    if (modeName == "ct_single") {
        // ct_single group-level summary histograms should be generic (no first-bin title).
        hRaw->SetTitle(";ct;N_{raw}");
        hCorr->SetTitle(";ct;N_{corr}");
        hBdtEff->SetTitle(";ct;BDT eff");
        hAcc->SetTitle(";ct;Acceptance #times efficiency");
        hAbso->SetTitle(";ct;#epsilon_{abso}");
        hEventLoss->SetTitle(";ct;Event loss / event splitting");
        hEventSplitting->SetTitle(";ct;Event splitting");
        hSignalLoss->SetTitle(";ct;Signal loss correction");
        hFitSigma->SetTitle(";ct;#sigma_{fit}");
        hFitMean->SetTitle(";ct;#mu_{fit}");
        hFitChi2->SetTitle(";ct;#chi^{2}/ndf");
        hSysSelection->SetTitle(";ct;#sigma_{syst}^{selection}");
        hSysAbsorption->SetTitle(";ct;#sigma_{syst}^{abso}");
        hSysBranching->SetTitle(";ct;#sigma_{syst}^{BR}");
        hSysTotal->SetTitle(";ct;#sigma_{syst}^{total}");
    }
    hRaw->SetDirectory(nullptr);
    hCorr->SetDirectory(nullptr);
    hBdtEff->SetDirectory(nullptr);
    hAcc->SetDirectory(nullptr);
    hAbso->SetDirectory(nullptr);
    hEventLoss->SetDirectory(nullptr);
    hEventSplitting->SetDirectory(nullptr);
    hSignalLoss->SetDirectory(nullptr);
    hFitSigma->SetDirectory(nullptr);
    hFitMean->SetDirectory(nullptr);
    hFitChi2->SetDirectory(nullptr);
    hSysSelection->SetDirectory(nullptr);
    hSysAbsorption->SetDirectory(nullptr);
    hSysBranching->SetDirectory(nullptr);
    hSysTotal->SetDirectory(nullptr);
    hRaw->SetStats(false);
    hCorr->SetStats(false);
    hBdtEff->SetStats(false);
    hAcc->SetStats(false);
    hAbso->SetStats(false);
    hEventLoss->SetStats(false);
    hEventSplitting->SetStats(false);
    hSignalLoss->SetStats(false);
    hFitSigma->SetStats(false);
    hFitMean->SetStats(false);
    hFitChi2->SetStats(false);
    hSysSelection->SetStats(false);
    hSysAbsorption->SetStats(false);
    hSysBranching->SetStats(false);
    hSysTotal->SetStats(false);
    std::vector<std::unique_ptr<RooPlot>> fitFrames;
    std::vector<std::unique_ptr<TCanvas>> stdDataFitCanvases;
    std::vector<std::unique_ptr<TF1>> shapeFits;
    std::vector<std::unique_ptr<TCanvas>> shapeFitCanvases;
    std::vector<SysBinArtifacts> sysArtifacts;
    std::unique_ptr<TH1D> hPeriodEventWeights;

    const std::string mcFileForAccGroup = ResolveAcceptanceMcFileForGroup(runCfg, group);
    const auto accVec = ComputeAcceptancePerBinWithErrors(corrCfg,
                                  group.items,
                                  edges,
                                  mcFileForAccGroup,
                                  &ptCtAccCache,
                                  &radCtAccCache,
                                  &spectrumAccCache);
    const bool applyAbsorptionCorrection = IsAbsorptionCorrectionEnabled(runCfg);
    std::vector<BinValueWithError> absoVec(group.items.size(), BinValueWithError{});
    const FrozenAbsorptionGroup *frozenAbsorptionGroup = nullptr;
    if (!frozenAbsorptionFile.empty()) {
        frozenAbsorptionGroup = &frozenAbsorptionGroups.at(group.dirName);
        absoVec = frozenAbsorptionGroup->bins;
    } else if (applyAbsorptionCorrection) {
        absoVec = ComputeAbsorptionPerBinWithErrors(corrCfg, group.items, edges, "", &ptCtAbsoCache, &radCtAbsoCache);
    }

    std::map<std::string, std::vector<double>> absoVecByFile;
    const bool enableAbsorptionSystematic = applyAbsorptionCorrection;
    if (runCfg.doSystematics && enableAbsorptionSystematic) {
        std::vector<std::string> absoFiles = runCfg.systAbsorptionFiles;
        if (absoFiles.empty() && !runCfg.mcFileForAbsorption.empty()) {
            absoFiles.push_back(runCfg.mcFileForAbsorption);
        }
        if (!runCfg.mcFileForAbsorption.empty() &&
            std::find(absoFiles.begin(), absoFiles.end(), runCfg.mcFileForAbsorption) == absoFiles.end()) {
            absoFiles.push_back(runCfg.mcFileForAbsorption);
        }
        for (const auto &absoFile : absoFiles) {
            const PtCtAbsorptionCache *ptCachePtr =
                (modeName == "pt_ct" && absoFile == runCfg.mcFileForAbsorption) ? &ptCtAbsoCache : nullptr;
            const RadCtAbsorptionCache *radCachePtr =
                (modeName == "rad_ct" && absoFile == runCfg.mcFileForAbsorption) ? &radCtAbsoCache : nullptr;
            absoVecByFile[absoFile] = ComputeAbsorptionPerBin(corrCfg, group.items, edges, absoFile, ptCachePtr, radCachePtr);
        }
    }

    double groupNEvents = 1.0;
    if ((modeName == "bdt_spectrum" || modeName == "topology_spectrum") && !group.items.empty()) {
        groupNEvents = GetNEvents(cfg, group.items.front().cenMin, group.items.front().cenMax);
        if (groupNEvents <= 0.0) groupNEvents = 1.0;
        auto periodWeights = GetPeriodEventWeights(cfg, group.items.front().cenMin, group.items.front().cenMax);
        if (!periodWeights.empty()) {
            hPeriodEventWeights = std::make_unique<TH1D>("h_period_event_weights",
                                                         ";Period;Data event weight",
                                                         static_cast<int>(periodWeights.size()),
                                                         0.5,
                                                         static_cast<double>(periodWeights.size()) + 0.5);
            hPeriodEventWeights->SetDirectory(nullptr);
            hPeriodEventWeights->SetStats(false);
            for (size_t ip = 0; ip < periodWeights.size(); ++ip) {
                hPeriodEventWeights->SetBinContent(static_cast<int>(ip + 1), periodWeights[ip].second);
                hPeriodEventWeights->GetXaxis()->SetBinLabel(static_cast<int>(ip + 1), periodWeights[ip].first.c_str());
            }
        }
    }

    for (const auto &item : group.items) {
        auto wp = GetWorkingPointForItem(modeName, runCfg.wpFile, item);
        const double bdtScore = wp.found ? wp.score : 0.0;
        const double bdtEff = wp.found ? wp.eff : 1.0;

        ProcessOneBinOptions oneBinOpt;
        oneBinOpt.dataTreeName = runCfg.dataTree;
        oneBinOpt.mcTreeName = runCfg.mcTree;
        oneBinOpt.massColumn = "fMassH3L";
        oneBinOpt.bdtScoreColumn = "model_output";
        oneBinOpt.mcMassSelection = "fMassH3L>2.95 && fMassH3L<3.02";
        oneBinOpt.useBdtCut = true;
        oneBinOpt.bdtCut = bdtScore;
        oneBinOpt.isMatter = runCfg.isMatter;
        oneBinOpt.enableQACapture = false;
        if (!runCfg.oneBinQaColumns.empty()) {
            oneBinOpt.qaColumns = runCfg.oneBinQaColumns;
        }
        oneBinOpt.throwOnError = IsCombinePeriodEnabled(cfg);
        std::vector<std::string> selParts;
        if (!runCfg.centralitySelection.empty()) selParts.push_back(runCfg.centralitySelection);
        if (!runCfg.additionalDataSelectionGeneral.empty()) selParts.push_back(runCfg.additionalDataSelectionGeneral);
        if (!runCfg.additionalDataSelection.empty()) selParts.push_back(runCfg.additionalDataSelection);
        if (!item.topologySelection.empty()) selParts.push_back(item.topologySelection);
        if (!selParts.empty()) {
            std::ostringstream expr;
            for (size_t j = 0; j < selParts.size(); ++j) {
                if (j) expr << " && ";
                expr << "(" << selParts[j] << ")";
            }
            oneBinOpt.dataSelection = expr.str();
        }

        const auto oneBinRes = ProcessOneBin(item, oneBinOpt, runCfg.fitCfg, runCfg.bkgFunc, runCfg.sigFunc, &rdfCache);
        if (!oneBinRes.success) {
            std::cerr << "[" << modeName << "] Skip bin " << item.label << ": " << oneBinRes.error << "\n";
            continue;
        }

        if (oneBinRes.massFit.frame) {
            const std::string frameName = "frame_data_" + item.label;
            auto *cloned = dynamic_cast<RooPlot *>(oneBinRes.massFit.frame->Clone(frameName.c_str()));
            if (cloned) {
                const std::string simpleBinTitle = BuildSimpleBinTitle(item);
                cloned->SetTitle(simpleBinTitle.c_str());
                fitFrames.emplace_back(cloned);
                const std::string canvasName = "canvas_" + frameName;
                auto cData = MakeDecoratedFitCanvas(canvasName,
                                                    cloned,
                                                    false,
                                                    runCfg.plotLabels,
                                                    runCfg.isMatter,
                                                    groupNEvents);
                if (cData) {
                    cData->SetTitle(simpleBinTitle.c_str());
                    stdDataFitCanvases.push_back(std::move(cData));
                }
            }
        }
        if (oneBinRes.massFit.frameMc) {
            const std::string frameNameMc = "frame_mc_" + item.label;
            auto *clonedMc = dynamic_cast<RooPlot *>(oneBinRes.massFit.frameMc->Clone(frameNameMc.c_str()));
            if (clonedMc) fitFrames.emplace_back(clonedMc);
        }

        if (runCfg.onTheFlyChecksEnabled && !captureOnly && onTheFlyAccumulator.Ready()) {
            auto dfDataForQa = detail::GetOrLoadSnapshotRdf(item.snapshotDataPath, runCfg.dataTree, &rdfCache);
            ROOT::RDF::RNode qaNode(*dfDataForQa);
            std::vector<std::string> qaTreeSelectionParts;
            if (!oneBinOpt.dataSelection.empty()) {
                qaNode = qaNode.Filter(oneBinOpt.dataSelection);
                qaTreeSelectionParts.push_back(oneBinOpt.dataSelection);
            }
            if (runCfg.isMatter == "matter") {
                qaNode = qaNode.Filter("fIsMatter > 0");
                qaTreeSelectionParts.push_back("fIsMatter > 0");
            } else if (runCfg.isMatter == "antimatter") {
                qaNode = qaNode.Filter("fIsMatter <= 0");
                qaTreeSelectionParts.push_back("fIsMatter <= 0");
            }
            const std::string bdtCutExpr = oneBinOpt.bdtScoreColumn + " > " + detail::FormatDoubleLiteral(bdtScore);
            qaNode = qaNode.Filter(bdtCutExpr);
            qaTreeSelectionParts.push_back(bdtCutExpr);
            if (runCfg.onTheFlyMassWindowNSigmas > 0.0 && oneBinRes.massFit.sigmaData > 0.0) {
                const double massMin = oneBinRes.massFit.meanData - runCfg.onTheFlyMassWindowNSigmas * oneBinRes.massFit.sigmaData;
                const double massMax = oneBinRes.massFit.meanData + runCfg.onTheFlyMassWindowNSigmas * oneBinRes.massFit.sigmaData;
                const std::string massCut = "fMassH3L >= " + detail::FormatDoubleLiteral(massMin) +
                                            " && fMassH3L <= " + detail::FormatDoubleLiteral(massMax);
                qaNode = qaNode.Filter(massCut);
                qaTreeSelectionParts.push_back(massCut);
            }
            AccumulateOnTheFlyChecks(qaNode, onTheFlyAccumulator);
            const bool skipQaTreeForBin =
                std::find(runCfg.onTheFlyQaTreeSkipLabels.begin(),
                          runCfg.onTheFlyQaTreeSkipLabels.end(),
                          item.label) != runCfg.onTheFlyQaTreeSkipLabels.end();
            if (!skipQaTreeForBin) {
                SnapshotOnTheFlyQaTreeFromFile(item.snapshotDataPath,
                                               runCfg.dataTree,
                                               JoinSelectionParts(qaTreeSelectionParts),
                                               onTheFlyAccumulator);
            }
        }

        GeneralHelper::MassFitResult closureCountFitRes;
        const GeneralHelper::MassFitResult *fitResPtr = &oneBinRes.massFit;
        if (runCfg.mcClosureTest) {
            closureCountFitRes.signal = static_cast<double>(oneBinRes.nDataSelected);
            closureCountFitRes.signalErr = std::sqrt(std::max(0.0, closureCountFitRes.signal));
            closureCountFitRes.significance =
                closureCountFitRes.signalErr > 0.0 ? closureCountFitRes.signal / closureCountFitRes.signalErr : 0.0;
            closureCountFitRes.significanceErr = 0.0;
            closureCountFitRes.meanData = oneBinRes.massFit.meanData;
            closureCountFitRes.meanDataErr = oneBinRes.massFit.meanDataErr;
            closureCountFitRes.sigmaData = oneBinRes.massFit.sigmaData;
            closureCountFitRes.sigmaDataErr = oneBinRes.massFit.sigmaDataErr;
            closureCountFitRes.sigmaMc = oneBinRes.massFit.sigmaMc;
            closureCountFitRes.sigmaMcErr = oneBinRes.massFit.sigmaMcErr;
            closureCountFitRes.chi2Data = oneBinRes.massFit.chi2Data;
            closureCountFitRes.chi2Mc = oneBinRes.massFit.chi2Mc;
            closureCountFitRes.ndfData = oneBinRes.massFit.ndfData;
            closureCountFitRes.ndfMc = oneBinRes.massFit.ndfMc;
            fitResPtr = &closureCountFitRes;
        }
        const auto &fitRes = *fitResPtr;
        const double xCenter = useCtAxis ? 0.5 * (item.ctMin + item.ctMax) : 0.5 * (item.ptMin + item.ptMax);
        const int ib = hRaw->FindBin(xCenter);
        const double acc = (static_cast<size_t>(ib - 1) < accVec.size()) ? accVec[static_cast<size_t>(ib - 1)].value : 1.0;
        const double accErr = (static_cast<size_t>(ib - 1) < accVec.size()) ? accVec[static_cast<size_t>(ib - 1)].error : 0.0;
        const double abso = (static_cast<size_t>(ib - 1) < absoVec.size()) ? absoVec[static_cast<size_t>(ib - 1)].value : 1.0;
        const double absoErr = (static_cast<size_t>(ib - 1) < absoVec.size()) ? absoVec[static_cast<size_t>(ib - 1)].error : 0.0;
        const auto evtLossCorr = isSpectrumMode ? GetSpectrumEventLossForBin(spectrumEvtSigLossCache, item) : BinValueWithError{1.0, 0.0};
        const auto evtSplittingCorr = isSpectrumMode ? GetSpectrumEventSplittingForBin(spectrumEvtSigLossCache, item) : BinValueWithError{1.0, 0.0};
        const auto sigLossCorr = isSpectrumMode ? GetSpectrumSignalLossForBin(spectrumEvtSigLossCache, item) : BinValueWithError{1.0, 0.0};

        const auto corrRes = ComputeCorrectedCounts(
            modeName,
            item,
            fitRes,
            acc,
            abso,
            bdtEff,
            evtLossCorr.value,
            evtSplittingCorr.value,
            sigLossCorr.value,
            groupNEvents,
            runCfg.branchingRatio,
            runCfg.deltaRap,
            runCfg.isMatter,
            runCfg.addAbsorptionCorrectionPtCt);
        const double corr = corrRes.value;

        hRaw->SetBinContent(ib, fitRes.signal);
        hRaw->SetBinError(ib, fitRes.signalErr);
        rawSumGroup += fitRes.signal;
        rawSumGroupErr2 += fitRes.signalErr * fitRes.signalErr;
        hCorr->SetBinContent(ib, corr);
        hCorr->SetBinError(ib, corrRes.error);
        hBdtEff->SetBinContent(ib, bdtEff);
        hBdtEff->SetBinError(ib, 0.0);
        hAcc->SetBinContent(ib, acc);
        hAcc->SetBinError(ib, accErr);
        hAbso->SetBinContent(ib, abso);
        hAbso->SetBinError(ib, absoErr);
        if (frozenAbsorptionGroup) {
            hAbso->GetSumw2()->SetAt(frozenAbsorptionGroup->errorSquares.at(static_cast<size_t>(ib - 1)), ib);
        }
        hEventLoss->SetBinContent(ib, evtLossCorr.value);
        hEventLoss->SetBinError(ib, evtLossCorr.error);
        hEventSplitting->SetBinContent(ib, evtSplittingCorr.value);
        hEventSplitting->SetBinError(ib, evtSplittingCorr.error);
        hSignalLoss->SetBinContent(ib, sigLossCorr.value);
        hSignalLoss->SetBinError(ib, sigLossCorr.error);
        hFitSigma->SetBinContent(ib, fitRes.sigmaData);
        hFitSigma->SetBinError(ib, fitRes.sigmaDataErr);
        hFitMean->SetBinContent(ib, fitRes.meanData);
        hFitMean->SetBinError(ib, fitRes.meanDataErr);
        hFitChi2->SetBinContent(ib, fitRes.chi2Data);
        if (applyBrSystematic) {
            hSysBranching->SetBinContent(ib, std::abs(corr) * runCfg.branchingRatioFractionalUncertainty);
        } else {
            hSysBranching->SetBinContent(ib, 0.0);
        }

        if (runCfg.doSystematics) {
            auto sysOut = RunSystematicsForBin(runCfg, group, item, rdfCache,
                                               corr,
                                               hCorr->GetBinError(ib),
                                               acc,
                                               abso,
                                               evtLossCorr.value,
                                               sigLossCorr.value,
                                               groupNEvents,
                                               ib,
                                               runCfg.doSystematics ? &trailLog : nullptr,
                                               &absoVecByFile,
                                               enableAbsorptionSystematic);
            hSysSelection->SetBinContent(ib, sysOut.selectionRms);
            hSysAbsorption->SetBinContent(ib, sysOut.absorptionRms);
            sysArtifacts.push_back(std::move(sysOut));
        }
        const double sysSelection = hSysSelection->GetBinContent(ib);
        const double sysAbsorption = hSysAbsorption->GetBinContent(ib);
        const double sysBranching = hSysBranching->GetBinContent(ib);
        const double sysTotal = std::sqrt(sysSelection * sysSelection +
                                          sysAbsorption * sysAbsorption +
                                          sysBranching * sysBranching);
        if (!captureOnly) {
            AppendCorrectionsCsv(csvPath, modeName, group.dirName, item, fitRes, corrRes,
                                 sysSelection, sysAbsorption, sysBranching, sysTotal);
        }
    }

    for (int ib = 1; ib <= hSysTotal->GetNbinsX(); ++ib) {
        const double fitV = hSysSelection->GetBinContent(ib);
        const double absoV = hSysAbsorption->GetBinContent(ib);
        const double brV = hSysBranching->GetBinContent(ib);
        hSysTotal->SetBinContent(ib, std::sqrt(fitV * fitV + absoV * absoV + brV * brV));
    }

    auto hFinalStat = std::unique_ptr<TH1D>(static_cast<TH1D *>(hCorr->Clone("h_final_spectrum_stat")));
    if (hFinalStat) hFinalStat->SetDirectory(nullptr);
    if (hFinalStat) hFinalStat->SetStats(false);
    std::unique_ptr<TGraphAsymmErrors> gFinalSys;
    if (hFinalStat) {
        gFinalSys = std::make_unique<TGraphAsymmErrors>(hFinalStat->GetNbinsX());
        gFinalSys->SetName("g_final_spectrum_sys");
        for (int ib = 1; ib <= hFinalStat->GetNbinsX(); ++ib) {
            const double x = hFinalStat->GetXaxis()->GetBinCenter(ib);
            const double y = hFinalStat->GetBinContent(ib);
            const double ex = 0.5 * hFinalStat->GetXaxis()->GetBinWidth(ib);
            const double ey = hSysTotal->GetBinContent(ib);
            gFinalSys->SetPoint(ib - 1, x, y);
            gFinalSys->SetPointError(ib - 1, ex, ex, ey, ey);
        }
    }

    if (!captureOnly && (modeName == "bdt_spectrum" || modeName == "topology_spectrum")) {
        IntegralYieldConfig postFitCfg;
        postFitCfg.nominalFitFunc = runCfg.integralFitFunc;
        postFitCfg.nominalFitFuncByCentrality = runCfg.integralFitFuncByCentrality;
        postFitCfg.fitFuncCandidates = runCfg.integralFitFuncs;
        postFitCfg.fitFuncCandidatesByCentrality = runCfg.integralFitFuncsByCentrality;
        postFitCfg.fitFuncParameters = runCfg.integralFitParameters;
        postFitCfg.fitFuncParametersByCentrality = runCfg.integralFitParametersByCentrality;
        postFitCfg.fitFixByCentrality = runCfg.integralFitFixByCentrality;
        postFitCfg.lowPtMaxFactor = runCfg.integralLowPtMaxFactor;
        postFitCfg.useMinosErrors = runCfg.integralFitUseMinosErrors;
        auto bwOut = BuildBlastWavePostFit(group, hCorr.get(), postFitCfg,
                                           runCfg.integratedYieldRangeMin, runCfg.integratedYieldRangeMax);
        state.meanPtSummaryRows.push_back(MeanPtCentralityResult{
            group.items.front().cenMin, group.items.front().cenMax, bwOut.meanPt});
        if (bwOut.fit) shapeFits.push_back(std::move(bwOut.fit));
        if (bwOut.canvas) shapeFitCanvases.push_back(std::move(bwOut.canvas));
    }
    if (modeName == "pt_ct") {
        auto expoOut = BuildExponentialPostFit(group.dirName,
                                               hCorr.get(),
                                               edges.front(),
                                               edges.back(),
                                               "#it{c}t (cm)");
        if (expoOut.fit) shapeFits.push_back(std::move(expoOut.fit));
        if (expoOut.canvas) shapeFitCanvases.push_back(std::move(expoOut.canvas));
        if (hTauPerPt && expoOut.hasTau && !group.items.empty()) {
            const double ptCenter = 0.5 * (group.items.front().ptMin + group.items.front().ptMax);
            const int ptBin = hTauPerPt->FindBin(ptCenter);
            hTauPerPt->SetBinContent(ptBin, expoOut.tauPs);
            hTauPerPt->SetBinError(ptBin, expoOut.tauPsErr);
        }
        if (hExpChi2NdfPerPt && expoOut.hasChi2Ndf && !group.items.empty()) {
            const double ptCenter = 0.5 * (group.items.front().ptMin + group.items.front().ptMax);
            const int ptBin = hExpChi2NdfPerPt->FindBin(ptCenter);
            hExpChi2NdfPerPt->SetBinContent(ptBin, expoOut.chi2Ndf);
            hExpChi2NdfPerPt->SetBinError(ptBin, 0.0);
        }
    }
    if (modeName == "rad_ct") {
        auto expoOut = BuildExponentialPostFit(group.dirName,
                                               hCorr.get(),
                                               edges.front(),
                                               edges.back(),
                                               "#it{c}t (cm)");
        if (expoOut.fit) shapeFits.push_back(std::move(expoOut.fit));
        if (expoOut.canvas) shapeFitCanvases.push_back(std::move(expoOut.canvas));
        if (hTauPerRad && expoOut.hasTau && !group.items.empty()) {
            const double radCenter = 0.5 * (group.items.front().radMin + group.items.front().radMax);
            const int radBin = hTauPerRad->FindBin(radCenter);
            hTauPerRad->SetBinContent(radBin, expoOut.tauPs);
            hTauPerRad->SetBinError(radBin, expoOut.tauPsErr);
        }
        if (hExpChi2NdfPerRad && expoOut.hasChi2Ndf && !group.items.empty()) {
            const double radCenter = 0.5 * (group.items.front().radMin + group.items.front().radMax);
            const int radBin = hExpChi2NdfPerRad->FindBin(radCenter);
            hExpChi2NdfPerRad->SetBinContent(radBin, expoOut.chi2Ndf);
            hExpChi2NdfPerRad->SetBinError(radBin, 0.0);
        }
    }
    if (modeName == "ct_single") {
        auto expoOut = BuildExponentialPostFit(group.dirName,
                                               hCorr.get(),
                                               edges.front(),
                                               edges.back(),
                                               "#it{c}t (cm)");
        if (expoOut.fit) shapeFits.push_back(std::move(expoOut.fit));
        if (expoOut.canvas) shapeFitCanvases.push_back(std::move(expoOut.canvas));

        const std::filesystem::path outDir = std::filesystem::path(runCfg.outputRoot).parent_path();
        std::filesystem::create_directories(outDir);
        const std::string txtName = "final_spectrum_expfit_" + SanitizeName(group.dirName) + ".txt";
        std::ofstream fitTxt(outDir / txtName, std::ios::out | std::ios::trunc);
        if (fitTxt.is_open()) {
            fitTxt << std::fixed << std::setprecision(6);
            fitTxt << "mode=ct_single\n";
            fitTxt << "group=" << group.dirName << "\n";
            if (!shapeFits.empty() && shapeFits.back()) {
                const double chi2 = shapeFits.back()->GetChisquare();
                const int ndf = shapeFits.back()->GetNDF();
                const double chi2Ndf = (ndf > 0) ? (chi2 / static_cast<double>(ndf)) : 0.0;
                const double fitProb = (ndf > 0) ? TMath::Prob(chi2, ndf) : 0.0;
                fitTxt << "lifetime_ps=" << expoOut.tauPs << "\n";
                fitTxt << "lifetime_err_ps=" << expoOut.tauPsErr << "\n";
                fitTxt << "chi2=" << chi2 << "\n";
                fitTxt << "ndf=" << ndf << "\n";
                fitTxt << "chi2_ndf=" << chi2Ndf << "\n";
                fitTxt << "fit_probability=" << fitProb << "\n";
            } else {
                fitTxt << "status=exp_fit_missing\n";
            }
        }
    }

    std::vector<std::unique_ptr<TH1D>> absorptionVariantOwned;
    std::vector<TH1D*> absorptionVariantPtrs;
    std::vector<std::string> absorptionVariantLabels;
    IntegralYieldResult integralResult;
    if (isSpectrumMode && !group.items.empty()) {
        for (const auto &kv : absoVecByFile) {
            const auto &absoVariant = kv.second;
            if (absoVariant.empty()) continue;
            auto hVar = std::unique_ptr<TH1D>(static_cast<TH1D *>(hCorr->Clone(("h_corr_absvar_" + SanitizeName(group.dirName) + "_" + SanitizeName(kv.first)).c_str())));
            hVar->SetDirectory(nullptr);
            for (int ib = 1; ib <= hVar->GetNbinsX(); ++ib) {
                if (static_cast<size_t>(ib - 1) >= absoVariant.size()) continue;
                const double absoStd = hAbso ? hAbso->GetBinContent(ib) : 1.0;
                const double absoVar = absoVariant[static_cast<size_t>(ib - 1)];
                if (absoStd <= 0.0 || absoVar <= 0.0) continue;
                const double scale = absoStd / absoVar;
                hVar->SetBinContent(ib, hCorr->GetBinContent(ib) * scale);
                hVar->SetBinError(ib, hCorr->GetBinError(ib) * std::abs(scale));
            }
            absorptionVariantPtrs.push_back(hVar.get());
            {
                auto itLabel = std::find(runCfg.systAbsorptionFiles.begin(), runCfg.systAbsorptionFiles.end(), kv.first);
                if (itLabel != runCfg.systAbsorptionFiles.end()) {
                    const size_t idxLabel = static_cast<size_t>(std::distance(runCfg.systAbsorptionFiles.begin(), itLabel));
                    if (idxLabel < runCfg.systAbsorptionFileLabels.size() && !runCfg.systAbsorptionFileLabels[idxLabel].empty()) {
                        absorptionVariantLabels.push_back(runCfg.systAbsorptionFileLabels[idxLabel]);
                    } else {
                        absorptionVariantLabels.push_back(kv.first);
                    }
                } else {
                    absorptionVariantLabels.push_back(kv.first);
                }
            }
            absorptionVariantOwned.push_back(std::move(hVar));
        }

        if (ratioCapture) {
            RatioCapturedGroup captured;
            captured.hRaw = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRaw->Clone("h_raw_counts")));
            captured.hCorrected = std::unique_ptr<TH1D>(static_cast<TH1D *>(hCorr->Clone("h_corrected_counts")));
            captured.hRaw->SetDirectory(nullptr);
            captured.hCorrected->SetDirectory(nullptr);
            captured.bins.resize(group.items.size());
            for (size_t iItem = 0; iItem < group.items.size(); ++iItem) {
                const std::string subName = MakeSysSubBinName(modeName, group.items[iItem]);
                auto itArt = std::find_if(sysArtifacts.begin(), sysArtifacts.end(),
                                          [&](const SysBinArtifacts &a) { return a.subBinName == subName; });
                if (itArt == sysArtifacts.end()) continue;
                captured.bins[iItem].acceptedCorrValuesByTrial = itArt->acceptedCorrValuesByTrial;
                captured.bins[iItem].trialVariationKeys = itArt->trialVariationKeys;
            }
            captured.absorptionVariantLabels = absorptionVariantLabels;
            for (const auto &hVar : absorptionVariantOwned) {
                if (!hVar) continue;
                auto clone = std::unique_ptr<TH1D>(static_cast<TH1D *>(hVar->Clone(hVar->GetName())));
                clone->SetDirectory(nullptr);
                captured.absorptionVariants.push_back(std::move(clone));
            }
            for (const auto &frame : fitFrames) {
                if (!frame) continue;
                auto *clone = dynamic_cast<RooPlot *>(frame->Clone(frame->GetName()));
                if (clone) captured.fitFrames.emplace_back(clone);
            }
            ratioCapture->groups[group.dirName] = std::move(captured);
        }

        if (!captureOnly) {
        std::vector<std::vector<double>> trailValuesByBin(static_cast<size_t>(hCorr->GetNbinsX()));
        std::vector<std::vector<double>> trailValuesByTrialBin(static_cast<size_t>(hCorr->GetNbinsX()));
        if (runCfg.doSystematics) {
            for (size_t iItem = 0; iItem < group.items.size(); ++iItem) {
                const std::string subName = MakeSysSubBinName(modeName, group.items[iItem]);
                auto itArt = std::find_if(sysArtifacts.begin(), sysArtifacts.end(),
                                          [&](const SysBinArtifacts &a) { return a.subBinName == subName; });
                if (itArt != sysArtifacts.end() && iItem < trailValuesByBin.size()) {
                    trailValuesByBin[iItem] = itArt->acceptedCorrValues;
                    trailValuesByTrialBin[iItem] = itArt->corrValuesByTrial;
                }
            }
        }

        IntegralYieldInput iInput;
        iInput.groupTag = group.dirName;
        iInput.cenMin = group.items.front().cenMin;
        iInput.cenMax = group.items.front().cenMax;
        iInput.hCorrected = hCorr.get();
        iInput.hCorrectedSyst = hSysTotal.get();
        iInput.absorptionVariants = absorptionVariantPtrs;
        iInput.absorptionVariantLabels = absorptionVariantLabels;
        iInput.measuredPtEdges = edges;
        iInput.trailCorrectedValuesByBin = trailValuesByBin;
        iInput.trailCorrectedValuesByTrialBin = trailValuesByTrialBin;

        IntegralYieldConfig iCfg;
        iCfg.nominalFitFunc = runCfg.integralFitFunc;
        iCfg.nominalFitFuncByCentrality = runCfg.integralFitFuncByCentrality;
        iCfg.fitFuncCandidates = runCfg.integralFitFuncs;
        iCfg.fitFuncCandidatesByCentrality = runCfg.integralFitFuncsByCentrality;
        iCfg.fitFuncParameters = runCfg.integralFitParameters;
        iCfg.fitFuncParametersByCentrality = runCfg.integralFitParametersByCentrality;
        iCfg.fitFixByCentrality = runCfg.integralFitFixByCentrality;
        iCfg.doSystematics = runCfg.doSystematics;
        iCfg.nTrailsForIntegralSyst = runCfg.nTrailsForIntegralSyst;
        iCfg.nCombinationsForExtrapolation = runCfg.nCombinationsForIntegralSystExtrapolation;
        iCfg.rejectFitFuncByChi2 = runCfg.rejectIntegralFitFuncByChi2;
        iCfg.fitFuncMaxChi2Ndf = runCfg.integralFitFuncMaxChi2Ndf;
        iCfg.fitFuncFallbackFraction = runCfg.integralFitFuncFallbackFraction;
        iCfg.gaussFitMaxChi2Ndf = runCfg.integralGaussFitMaxChi2Ndf;
        iCfg.extrapToyMaxChi2Ndf = runCfg.integralExtrapToyMaxChi2Ndf;
        iCfg.statFitCovMaxFraction = runCfg.integralStatFitCovMaxFraction;
        iCfg.fitRangeMin = runCfg.integralFitRangeMin;
        iCfg.fitRangeMax = runCfg.integralFitRangeMax;
        iCfg.integrateMin = runCfg.integratedYieldRangeMin;
        iCfg.integrateMax = runCfg.integratedYieldRangeMax;
        iCfg.lowPtMaxFactor = runCfg.integralLowPtMaxFactor;
        iCfg.useMinosErrors = runCfg.integralFitUseMinosErrors;
        iCfg.branchingRatioFractionalUncertainty = runCfg.branchingRatioFractionalUncertainty;
        iCfg.absorptionLength = runCfg.absorptionLength;
        iCfg.usePerformanceLabel = runCfg.plotLabels.usePerformance;
        iCfg.performanceLabel = runCfg.plotLabels.performanceLabel;
        iCfg.collisionSystem = runCfg.plotLabels.collisionSystem;
        iCfg.collisionEnergy = runCfg.plotLabels.collisionEnergy;
        iCfg.period = runCfg.plotLabels.period;
        iCfg.periodMark = runCfg.plotLabels.periodMark;
        iCfg.isMatter = runCfg.isMatter;

        const auto activeIntegralFitCandidates =
            ResolveCentralityFitFunctionCandidates(iCfg, group.items.front().cenMin, group.items.front().cenMax);
        const std::string activeIntegralNominal =
            ResolveCentralityNominalFitFunction(iCfg, group.items.front().cenMin, group.items.front().cenMax);
        std::cout << "[Info] Run integrated-yield for " << group.dirName
                  << " with nominal=" << activeIntegralNominal
                  << ", candidates=" << activeIntegralFitCandidates.size()
                  << " [";
        for (std::size_t iCand = 0; iCand < activeIntegralFitCandidates.size(); ++iCand) {
            if (iCand) std::cout << ",";
            std::cout << activeIntegralFitCandidates[iCand];
        }
        std::cout << "]"
                  << ", nTrails=" << iCfg.nTrailsForIntegralSyst
                  << std::endl;
        integralResult = ComputeIntegralYield(iInput, iCfg, runCfg.randomSeed + static_cast<int>(group.items.front().cenMin * 10.0));
        if (integralResult.ok) {
            integralSummaryRows.push_back(IntegralSummaryRow{
                iInput.cenMin,
                iInput.cenMax,
                integralResult.value,
                integralResult.statErr,
                integralResult.systExtrapolation,
                integralResult.systFitFunction,
                integralResult.systAbsorption,
                integralResult.systTrails,
                integralResult.systBranchingRatio,
                integralResult.systTotal});
            for (const auto &fitRow : integralResult.fitParameterRows) {
                integralFitParameterRows.push_back(IntegralFitParameterSummaryRow{
                    iInput.cenMin,
                    iInput.cenMax,
                    fitRow});
            }
        } else {
            std::cout << "[Warn] Integrated-yield skipped for " << group.dirName
                      << " (see IntegralYield logs above for failure step)"
                      << std::endl;
        }
        }
    }

    std::unique_ptr<TH1D> hRawOverNevts;
    std::unique_ptr<TCanvas> cRawOverNevts;
    if (isSpectrumMode) {
        const double rawErrGroup = std::sqrt(std::max(0.0, rawSumGroupErr2));
        hRawOverNevts = MakeRawOverNevtsHist("h_raw_over_nevents", rawSumGroup, rawErrGroup, groupNEvents, group.dirName);
        cRawOverNevts = MakeRawOverNevtsCanvas("c_raw_over_nevents", hRawOverNevts.get(), rawSumGroup, rawErrGroup, groupNEvents, group.dirName, periodTag);
        totalRawOverNevts += rawSumGroup;
        totalEventsOverNevts += groupNEvents;
        totalRawErr2OverNevts += rawSumGroupErr2;
    }

    TF1 *finalStdFit = shapeFits.empty() ? nullptr : shapeFits.front().get();
    const std::string finalXAxisTitle = useCtAxis ? "#it{c}t (cm)" : "#it{p}_{T} (GeV/#it{c})";
    const std::string finalExtraText = group.dirName;

    WriteGroupOutput(fout,
                     group.dirName,
                     hRaw.get(),
                     hCorr.get(),
                     hBdtEff.get(),
                     hAcc.get(),
                     hAbso.get(),
                     hEventLoss.get(),
                     hEventSplitting.get(),
                     hSignalLoss.get(),
                     hFitSigma.get(),
                     hFitMean.get(),
                     hFitChi2.get(),
                     hPeriodEventWeights.get(),
                     hRawOverNevts.get(),
                     cRawOverNevts.get(),
                     hSysSelection.get(),
                     hSysAbsorption.get(),
                     hSysBranching.get(),
                     hSysTotal.get(),
                     hFinalStat.get(),
                     gFinalSys.get(),
                     runCfg.doSystematics ? &sysArtifacts : nullptr,
                     &fitFrames,
                     &stdDataFitCanvases,
                     &shapeFits,
                     &shapeFitCanvases,
                     finalStdFit,
                     finalXAxisTitle,
                     finalExtraText,
                     &runCfg.plotLabels,
                     runCfg.isMatter,
                     groupNEvents,
                     nullptr,
                     &absorptionVariantPtrs,
                     &absorptionVariantLabels);

    if (!captureOnly) {
        std::vector<MassFitOverviewPanel> panels;
        for (const auto &item : group.items) {
            const std::string name = "canvas_frame_data_" + item.label;
            TCanvas *source = nullptr;
            for (const auto &canvas : stdDataFitCanvases) {
                if (canvas && name == canvas->GetName()) { source = canvas.get(); break; }
            }
            panels.push_back({BuildSimpleBinTitle(item), source});
        }
        auto overview = MakeMassFitOverviewCanvas("c_mass_fit_overview_" + group.dirName,
            "Invariant-mass fits: " + (isSpectrumMode ? BuildCentralityText(group.dirName) :
                modeName == "ct_single" ? std::string("all ct bins") : BuildSimpleGroupTitle(group.items, group.dirName)), panels);
        auto *directory = fout.GetDirectory((group.dirName + "/std").c_str());
        if (directory && overview) {
            TDirectory::TContext output(directory);
            overview->Write(overview->GetName(), TObject::kOverwrite);
        }
    }

    if (!captureOnly && (modeName == "pt_ct" || modeName == "rad_ct") && !group.items.empty()) {
        const auto &first = group.items.front();
        state.daughterDistributionGroups.push_back({group.dirName,
            BuildSimpleGroupTitle(group.items, group.dirName),
            modeName == "rad_ct" ? first.radMin : first.ptMin});
    }

    if (isSpectrumMode && integralResult.ok) {
        TDirectory *groupDir = fout.GetDirectory(group.dirName.c_str());
        if (groupDir) {
            TDirectory *intDir = groupDir->GetDirectory("integral_yield");
            if (!intDir) intDir = groupDir->mkdir("integral_yield");
            if (intDir) {
                intDir->cd();
                if (integralResult.fNominal) integralResult.fNominal->Write("f_integral_nominal", TObject::kOverwrite);
                for (size_t i = 0; i < integralResult.fFitCandidates.size(); ++i) {
                    if (integralResult.fFitCandidates[i]) {
                        integralResult.fFitCandidates[i]->Write(Form("f_integral_candidate_%zu", i), TObject::kOverwrite);
                    }
                }
                if (integralResult.hExtrapRatioDist) integralResult.hExtrapRatioDist->Write("h_integral_extrap_ratio", TObject::kOverwrite);
                if (integralResult.hIntegralTrailDist) integralResult.hIntegralTrailDist->Write("h_integral_trails", TObject::kOverwrite);
                if (integralResult.hAbsorptionYieldScan) integralResult.hAbsorptionYieldScan->Write("h_integral_absorption_scan", TObject::kOverwrite);
                if (integralResult.hSystSources) integralResult.hSystSources->Write("h_integral_syst_sources", TObject::kOverwrite);
                if (integralResult.hSystSourceFractions) integralResult.hSystSourceFractions->Write("h_integral_syst_source_fractions", TObject::kOverwrite);
                if (integralResult.hIntegralYieldOneBin) integralResult.hIntegralYieldOneBin->Write("h_integral_yield_onebin", TObject::kOverwrite);
                if (integralResult.cNominalAndFunctions) integralResult.cNominalAndFunctions->Write("c_integral_fit_functions", TObject::kOverwrite);
                if (integralResult.cFitFunctionParameters) integralResult.cFitFunctionParameters->Write("c_integral_fit_function_parameters", TObject::kOverwrite);
                if (integralResult.cExtrapolation) integralResult.cExtrapolation->Write("c_integral_extrapolation", TObject::kOverwrite);
                if (integralResult.cAbsorptionYieldScan) integralResult.cAbsorptionYieldScan->Write("c_integral_absorption_scan", TObject::kOverwrite);
                if (integralResult.cTrails) integralResult.cTrails->Write("c_integral_trails", TObject::kOverwrite);
                if (integralResult.cSources) integralResult.cSources->Write("c_integral_syst_sources", TObject::kOverwrite);
                if (integralResult.cIntegralYieldOneBin) integralResult.cIntegralYieldOneBin->Write("c_integral_yield_onebin", TObject::kOverwrite);
            }
        }
    }

}

} // namespace
} // namespace UnifiedAnalysis
