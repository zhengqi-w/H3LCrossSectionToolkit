#pragma once

#include "Dependencies.h"
#include "GroupPipeline.h"
#include "SpectrumSummary.h"
#include "LifetimeSummary.h"
#include "PdfExport.h"

namespace UnifiedAnalysis { namespace {

int RunSpectrumMode(const GeneralHelper::Json &cfg,
                    const BinPlan &plan,
                    const std::string &modeName,
                    SpectrumRatioCapture *ratioCapture = nullptr) {
    if (plan.items.empty()) {
        throw std::runtime_error("Bin plan is empty for mode: " + modeName);
    }

    const RunConfig runCfg = BuildRunConfig(cfg, modeName);
    const auto corrCfg = BuildCorrectionConfig(runCfg);
    const std::vector<GroupContext> groups = BuildGroups(modeName, plan);
    const std::string outputDir = std::filesystem::path(runCfg.outputRoot).parent_path().string();
    const std::string csvPath = outputDir + "/corrections_all.csv";
    const std::string integratedYieldCsvPath = outputDir + "/integrated_yield_summary.csv";
    const bool captureOnly = ratioCapture != nullptr;
    const std::string frozenAbsorptionFile = FrozenAbsorptionFileFromConfig(cfg);
    std::map<std::string, FrozenAbsorptionGroup> frozenAbsorptionGroups;
    GeneralHelper::Json frozenAbsorptionRecord;
    if (!frozenAbsorptionFile.empty()) {
        if (runCfg.doSystematics || captureOnly) {
            throw std::runtime_error("Frozen absorption replay supports standard-only analysis without systematics or charge-ratio capture");
        }
        const auto source = std::filesystem::canonical(frozenAbsorptionFile);
        if (source == std::filesystem::weakly_canonical(runCfg.outputRoot) ||
            (std::filesystem::exists(runCfg.outputRoot) && std::filesystem::equivalent(source, runCfg.outputRoot))) {
            throw std::runtime_error("Frozen absorption source must not be the output ROOT file");
        }
        frozenAbsorptionRecord = {{"validation_replay", true},
                                  {"classification", "controlled_frozen_absorption_replay"},
                                  {"independent_absorption_recomputation", false},
                                  {"source_file", source.string()},
                                  {"mode", modeName}, {"is_matter", runCfg.isMatter},
                                  {"groups", GeneralHelper::Json::object()}};
        for (const auto &group : groups) {
            const auto edges = BuildAxisEdges(modeName, group.items);
            auto frozen = ReadFrozenAbsorptionGroup(frozenAbsorptionFile, modeName, runCfg.isMatter, group.dirName, edges);
            auto &record = frozenAbsorptionRecord["groups"][group.dirName];
            record["object"] = group.dirName + "/std/h_absorption";
            record["edges"] = edges;
            record["values"] = GeneralHelper::Json::array();
            record["errors"] = GeneralHelper::Json::array();
            for (const auto &bin : frozen.bins) {
                if (!IsAbsorptionCorrectionEnabled(runCfg) && (bin.value != 1.0 || bin.error != 0.0)) {
                    throw std::runtime_error("Frozen absorption must be unity with zero error when absorption correction is disabled");
                }
                record["values"].push_back(bin.value);
                record["errors"].push_back(bin.error);
            }
            frozenAbsorptionGroups.emplace(group.dirName, std::move(frozen));
        }
        std::cout << "[ValidationReplay] controlled frozen absorption from " << source
                  << "; this is not an independent absorption recomputation" << std::endl;
    }

    // Clear previous CSV before appending new rows for this run.
    if (!captureOnly) {
        std::error_code ec;
        std::filesystem::remove(csvPath, ec);
        std::filesystem::remove(integratedYieldCsvPath, ec);
    }

    const bool isSpectrumMode = (modeName == "bdt_spectrum" || modeName == "topology_spectrum");
    const bool isLifetimeMode = (modeName == "ct_single" || modeName == "pt_ct" || modeName == "rad_ct");
    const bool applyBrSystematic = runCfg.doSystematics &&
                                   (isSpectrumMode || isLifetimeMode) &&
                                   runCfg.branchingRatioFractionalUncertainty > 0.0;
    const std::string periodTag = runCfg.plotLabels.periodMark.empty()
                                      ? runCfg.plotLabels.period
                                      : runCfg.plotLabels.period + "_" + runCfg.plotLabels.periodMark;

    SpectrumRunState state;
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

    std::unique_ptr<TFile> foutOwner;
    if (captureOnly) {
        foutOwner = std::make_unique<TMemFile>(("ratio_capture_" + SanitizeName(runCfg.isMatter) + ".root").c_str(), "RECREATE");
    } else {
        std::filesystem::create_directories(std::filesystem::path(runCfg.outputRoot).parent_path());
        foutOwner = std::make_unique<TFile>(runCfg.outputRoot.c_str(), "RECREATE");
    }
    TFile &fout = *foutOwner;
    if (fout.IsZombie()) {
        throw std::runtime_error("Cannot open output ROOT: " + runCfg.outputRoot);
    }
    if (!frozenAbsorptionFile.empty()) {
        std::ofstream record(outputDir + "/frozen_absorption_replay.json");
        record << frozenAbsorptionRecord.dump(2) << '\n';
        record.close();
        if (!record) throw std::runtime_error("Cannot write frozen absorption replay provenance");
    }

    if (modeName == "pt_ct") {
        if (corrCfg.mcFilesForAcceptance.size() > 1) {
            ptCtAccCache = BuildWeightedPtCtAcceptanceCache(corrCfg);
        } else {
            ptCtAccCache = BuildPtCtAcceptanceCache(corrCfg, runCfg.mcFileForAcceptance);
        }
        if (runCfg.addAbsorptionCorrectionPtCt && frozenAbsorptionFile.empty()) {
            ptCtAbsoCache = BuildPtCtAbsorptionCache(corrCfg, runCfg.mcFileForAbsorption);
        }
    } else if (modeName == "rad_ct") {
        if (corrCfg.mcFilesForAcceptance.size() > 1) {
            radCtAccCache = BuildWeightedRadCtAcceptanceCache(corrCfg);
        } else {
            radCtAccCache = BuildRadCtAcceptanceCache(corrCfg, runCfg.mcFileForAcceptance);
        }
        if (runCfg.addAbsorptionCorrectionPtCt && frozenAbsorptionFile.empty()) {
            radCtAbsoCache = BuildRadCtAbsorptionCache(corrCfg, runCfg.mcFileForAbsorption);
        }
    } else if (isSpectrumMode) {
        const std::string mcFileForAccSpectrum = ResolveAcceptanceMcFileForGroup(runCfg, GroupContext{});
        if (corrCfg.mcFilesForAcceptance.size() > 1) {
            spectrumAccCache = BuildWeightedSpectrumAcceptanceCache(corrCfg);
        } else {
            spectrumAccCache = BuildSpectrumAcceptanceCache(corrCfg, mcFileForAccSpectrum);
        }
        spectrumEvtSigLossCache = BuildSpectrumEventSignalLossCache(corrCfg,
                                                                    runCfg.eventSignalLossFile,
                                                                    runCfg.mcFileForAcceptance,
                                                                    runCfg.addEventSignalLossCenPt);
    }

    onTheFlyQaColumns = runCfg.oneBinQaColumns;
    if (runCfg.onTheFlyChecksEnabled && !captureOnly) {
        onTheFlyAccumulator.Init(onTheFlyQaColumns,
                                 runCfg.onTheFlyVariables,
                                 runCfg.oneBinQaPairs,
                                 runCfg.oneBinQaAxisPool,
                                 runCfg.saveOnTheFlyQaTree,
                                 runCfg.onTheFlyQaTreeMaxEntriesPerBin);
    }

    if (runCfg.doSystematics && !captureOnly) {
        const std::filesystem::path sysOutDir = std::filesystem::path(runCfg.outputRoot).parent_path() / "sys";
        std::filesystem::create_directories(sysOutDir);
        const std::filesystem::path trailLogPath = sysOutDir / "trails.log";
        trailLog.open(trailLogPath.string(), std::ios::out | std::ios::trunc);
        if (trailLog.is_open()) {
            trailLog << "trail,group,label,bdt_score,bdt_eff,bkg_func,sig_func,chi2ndf,significance,raw,raw_err,corr,corr_err,pass\n";
        }
    }

    if (modeName == "pt_ct" && runCfg.ptBins.size() >= 2) {
        hTauPerPt = std::make_unique<TH1D>("tau_per_ptbin",
                                           ";#it{p}_{T} (GeV/#it{c});#tau (ps)",
                                           static_cast<int>(runCfg.ptBins.size() - 1),
                                           runCfg.ptBins.data());
        hTauPerPt->SetDirectory(nullptr);
        hTauPerPt->SetStats(false);
        hExpChi2NdfPerPt = std::make_unique<TH1D>("exp_chi2ndf_per_ptbin",
                                                  ";#it{p}_{T} (GeV/#it{c});Exponential fit #chi^{2}/ndf",
                                                  static_cast<int>(runCfg.ptBins.size() - 1),
                                                  runCfg.ptBins.data());
        hExpChi2NdfPerPt->SetDirectory(nullptr);
        hExpChi2NdfPerPt->SetStats(false);
    }
    if (modeName == "rad_ct" && runCfg.radBins.size() >= 2) {
        hTauPerRad = std::make_unique<TH1D>("tau_per_radbin",
                                            ";DecayRadius (cm);#tau (ps)",
                                            static_cast<int>(runCfg.radBins.size() - 1),
                                            runCfg.radBins.data());
        hTauPerRad->SetDirectory(nullptr);
        hTauPerRad->SetStats(false);
        hExpChi2NdfPerRad = std::make_unique<TH1D>("exp_chi2ndf_per_radbin",
                                                   ";DecayRadius (cm);Exponential fit #chi^{2}/ndf",
                                                   static_cast<int>(runCfg.radBins.size() - 1),
                                                   runCfg.radBins.data());
        hExpChi2NdfPerRad->SetDirectory(nullptr);
        hExpChi2NdfPerRad->SetStats(false);
    }

    const SpectrumRunContext context{
        cfg, runCfg, corrCfg, modeName, outputDir, csvPath, integratedYieldCsvPath, captureOnly, frozenAbsorptionFile, frozenAbsorptionGroups, isSpectrumMode, isLifetimeMode, applyBrSystematic, periodTag, fout, ratioCapture
    };

    for (const auto &group : groups) {
        ProcessSpectrumGroup(group, context, state);
    }

    WriteSpectrumSummary(context, state);
    WriteLifetimeSummary(context, state);

    if (runCfg.onTheFlyChecksEnabled && !captureOnly) {
        WriteOnTheFlyChecksOutput(runCfg.onTheFlyChecksRoot,
                                  onTheFlyAccumulator,
                                  runCfg.saveChecksPdf,
                                  runCfg.onTheFlyChecksPdfDir,
                                  runCfg.saveOnTheFlyQaTree);
    }

    fout.Close();
    if (!captureOnly) SaveResultsToPdfIfRequested(runCfg);

    return 0;
}

} // namespace
} // namespace UnifiedAnalysis
