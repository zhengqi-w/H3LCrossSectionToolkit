#pragma once

#include "PeriodRouting.h"

namespace UnifiedAnalysis { namespace {

struct RunConfig {
    std::string mode;
    std::string dataTree;
    std::string mcTree;
    std::string wpFile;
    std::string outputRoot;
    std::string bkgFunc;
    std::string sigFunc;
    std::string isMatter;
    std::string matterSuffix;
    std::string mcFileForAcceptance;
    std::vector<std::string> mcFilesForAcceptance;
    std::vector<double> mcFileWeights;
    std::vector<std::vector<double>> mcFileWeightsByCentrality;
    bool mcClosureTest{false};
    std::string eventSignalLossFile;
    std::string eventSignalLossMethod{"multiplicity"};
    std::vector<double> cenBins;
    std::vector<double> relatedMultiplicityCenter;
    std::vector<double> relatedMultiplicityUncertainty;
    std::vector<std::vector<double>> ptBinsByCentrality;
    std::vector<std::vector<std::string>> topologySelectionsByCentrality;
    bool useSpectrumMcCentralityOverrides{false};
    std::vector<BinningCorrectionConfig::SpectrumMcCentralityOverride> spectrumMcCentralityOverrides;
    std::vector<bool> addEventSignalLossCenPt;
    std::string mcFileForAbsorption;
    double originalCtaoAbsorption{7.6};
    std::string absorptionTree;
    std::string scoreEffDir;
    std::string basicSelectionDataForMcEff;
    bool mcAcceptanceRequireTwoBody{true};
    bool mcAcceptanceConstrainDenominatorOuterBin{true};
    bool useCalibratedItsNsigma{false};
    std::vector<double> calibratedItsMcSignalParameters;
    double calibratedItsMcRelativeResolution{0.10};
    std::vector<std::vector<double>> calibratedItsMcSignalParametersByFile;
    std::vector<double> calibratedItsMcRelativeResolutionByFile;
    std::string additionalDataSelectionGeneral;
    std::string additionalDataSelection;
    std::string centralitySelection;
    bool enableOneBinQa{false};
    bool onTheFlyChecksEnabled{false};
    bool saveChecksPdf{false};
    bool saveOnTheFlyQaTree{false};
    bool saveResultsToPdf{false};
    double onTheFlyMassWindowNSigmas{0.0};
    long long onTheFlyQaTreeMaxEntriesPerBin{-1};
    std::vector<std::string> onTheFlyQaTreeSkipLabels;
    std::vector<std::string> oneBinQaColumns;
    std::vector<std::string> onTheFlyVariables;
    std::vector<Hist2DPair> oneBinQaPairs;
    std::unordered_map<std::string, AxisSpec> oneBinQaAxisPool;
    std::string onTheFlyChecksRoot;
    std::string onTheFlyChecksPdfDir;
    std::vector<double> ptBins;
    std::vector<std::vector<double>> ctBinsByPt;
    std::vector<double> radBins;
    std::vector<std::vector<double>> ctBinsByRad;
    bool addAbsorptionCorrectionPtCt{false};

    bool doSystematics{false};
    int randomSeed{40};
    int systNtrails{200};
    int nTrailsForIntegralSyst{1000};
    int nCombinationsForIntegralSystExtrapolation{500};
    int nBinsForFit{100};
    int systBdtScoreNPoints{20};
    double systThrChi2Ndf{2.0};
    double systThrSignificance{2.5};
    std::vector<std::string> systBkgFuncs;
    std::vector<std::string> systSigFuncs;
    std::vector<std::string> systAbsorptionFiles;
    std::vector<std::string> systAbsorptionFileLabels;
    std::vector<std::string> integralFitFuncs;
    std::map<std::string, std::vector<std::string>> integralFitFuncsByCentrality;
    std::map<std::string, SpectrumFunctionConfig> integralFitParameters;
    std::map<std::string, std::map<std::string, SpectrumFunctionConfig>> integralFitParametersByCentrality;
    std::map<std::string, bool> integralFitFixByCentrality;
    std::string integralFitFunc{"fBGBW"};
    std::map<std::string, std::string> integralFitFuncByCentrality;
    bool rejectIntegralFitFuncByChi2{false};
    double integralFitFuncMaxChi2Ndf{5.0};
    double integralFitFuncFallbackFraction{0.20};
    double integralGaussFitMaxChi2Ndf{3.0};
    double perPtBinGaussFitMaxChi2Ndf{3.0};
    double integralExtrapToyMaxChi2Ndf{-1.0};
    double integralStatFitCovMaxFraction{0.20};
    double integralFitRangeMin{0.0};
    double integralFitRangeMax{10.0};
    double integratedYieldRangeMin{0.0};
    double integratedYieldRangeMax{10.0};
    double integralLowPtMaxFactor{10.0};
    bool integralFitUseMinosErrors{false};
    double absorptionLength{0.5};

    double branchingRatio{0.25};
    double branchingRatioFractionalUncertainty{0.0};
    double deltaRap{2.0};

    GeneralHelper::MassFitConfig fitCfg;
    PlotLabelConfig plotLabels;
};

std::string JoinSelectionParts(const std::vector<std::string> &parts) {
    std::ostringstream os;
    bool first = true;
    for (const auto &part : parts) {
        if (part.empty()) continue;
        if (!first) os << " && ";
        os << "(" << part << ")";
        first = false;
    }
    return os.str();
}

int DynamicItsLayerMode(const std::string &value) {
    std::string text = value.empty() ? "all_outer_no_inner" : value;
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return c == '-' ? '_' : static_cast<char>(std::tolower(c));
    });
    if (text == "all_outer_no_inner" || text == "outer_all_no_inner" ||
        text == "all_outer_and_no_inner" || text == "no_inner_all_outer") return 0;
    if (text == "all_outer" || text == "outer_all") return 1;
    if (text == "any_outer_no_inner" || text == "outer_any_no_inner" ||
        text == "any_outer_and_no_inner") return 2;
    if (text == "any_outer" || text == "outer_any") return 3;
    throw std::runtime_error("dynamic_its_cluster_selection.layer_mode must be one of all_outer_no_inner, all_outer, any_outer_no_inner, any_outer");
}

int DynamicItsDaughterMode(const std::string &value) {
    std::string text = value.empty() ? "both" : value;
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return c == '-' ? '_' : static_cast<char>(std::tolower(c));
    });
    if (text == "both" || text == "all") return 0;
    if (text == "he3" || text == "he" || text == "helion") return 1;
    if (text == "pi" || text == "pion") return 2;
    if (text == "either" || text == "any") return 3;
    throw std::runtime_error("dynamic_its_cluster_selection.daughter_mode must be one of both, he3, pi, either");
}

std::string BuildDynamicItsSelectionExpression(const GeneralHelper::Json &selection) {
    const auto block = selection.value("dynamic_its_cluster_selection", GeneralHelper::Json::object());
    if (!block.is_object() || !block.value("enable", false)) return "";
    const double tolerance = block.value("tolerance_cm", block.value("tolerance", 0.2));
    if (tolerance < 0.0) {
        throw std::runtime_error("dynamic_its_cluster_selection.tolerance_cm must be non-negative");
    }
    const int layerMode = DynamicItsLayerMode(GetS(block, "layer_mode", "all_outer_no_inner"));
    const int daughterMode = DynamicItsDaughterMode(GetS(block, "daughter_mode", "both"));
    const std::string radiusVar = GetS(block, "radius_var", "fDecRad");
    const std::string heVar = GetS(block, "he_cluster_var", "fITSclusterSizesHe");
    const std::string piVar = GetS(block, "pi_cluster_var", "fITSclusterSizesPi");
    return Form("Physics::ITSClusterSelection::PassCandidate(%s, %s, %s, %.16g, %d, %d)",
                heVar.c_str(), piVar.c_str(), radiusVar.c_str(), tolerance, layerMode, daughterMode);
}

RunConfig BuildRunConfig(const GeneralHelper::Json &cfg, const std::string &mode) {
    RunConfig out;
    out.mode = mode;

    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto path = common.value("path", GeneralHelper::Json::object());
    const auto trees = common.value("tree_names", GeneralHelper::Json::object());
    const auto tags = common.value("tags", GeneralHelper::Json::object());
    const auto params = common.value("parameters", GeneralHelper::Json::object());
    const auto commonSel = common.value("selection", GeneralHelper::Json::object());

    const auto analysis = cfg.value("analysis", GeneralHelper::Json::object());
    const auto preprocess = cfg.value("preprocess", GeneralHelper::Json::object());
    const auto preprocessBdt = preprocess.value("bdt", GeneralHelper::Json::object());
    const auto execution = cfg.value("execution", GeneralHelper::Json::object());
    const auto checks = cfg.value("checks", GeneralHelper::Json::object());
    const auto checksGeneral = checks.value("general", GeneralHelper::Json::object());
    const auto onFlyChecks = checks.value("hypertriton_onthefly_checks", GeneralHelper::Json::object());
    const auto fit = analysis.value("fit", GeneralHelper::Json::object());
    const auto selection = analysis.value("selection", GeneralHelper::Json::object());
    const auto syst = analysis.value("systematics", GeneralHelper::Json::object());
    const auto modeProfiles = analysis.value("mode_profiles", GeneralHelper::Json::object());
    const auto profile = modeProfiles.value(mode, GeneralHelper::Json::object());
    const auto corrections = analysis.value("corrections", GeneralHelper::Json::object());
    const auto commonBinning = common.value("binning", GeneralHelper::Json::object());

    out.dataTree = GetS(trees, "data", "O2hypcands");
    out.mcTree = GetS(trees, "mc", "O2mchypcands");
    out.absorptionTree = GetS(trees, "absorption", "he3candidates");
    out.wpFile = ResolveWpFile(cfg, mode);
    out.scoreEffDir = ResolveScoreEffDir(cfg, mode);
    out.bkgFunc = GetS(fit, "bkg_fit_func", "pol2");
    out.sigFunc = GetS(fit, "signal_fit_func", "dscb");
    out.isMatter = GetS(selection, "is_matter", "both");
    out.matterSuffix = MatterSuffixFromConfig(cfg);
    out.basicSelectionDataForMcEff = JoinSelectionParts({GetS(commonSel, "basic_selection_data", ""),
                                                         BuildDynamicItsSelectionExpression(commonSel)});
    out.mcAcceptanceRequireTwoBody = commonSel.value("mc_acceptance_require_two_body",
                                                     commonSel.value("is_two_body_selected", true));
    out.mcAcceptanceConstrainDenominatorOuterBin =
        profile.value("mc_acceptance_outer_bin_cut_denominator",
                      commonSel.value("mc_acceptance_outer_bin_cut_denominator", true));
    out.useCalibratedItsNsigma = preprocessBdt.value("use_calibrated_its_nsigma", false);
    const auto itsCalib = preprocessBdt.value("calibrated_its_nsigma", GeneralHelper::Json::object());
    const auto itsPeriodCalibrations = itsCalib.value("periods", GeneralHelper::Json::object());
    auto itsMcCalib = itsCalib.value("mc", GeneralHelper::Json::object());
    std::string itsMcCalibSource = IsCombinePeriodEnabled(cfg) ? "merged per-period mc" : "default mc";
    if (!IsCombinePeriodEnabled(cfg)) {
        const std::string periodTag = GetS(tags, "period", "");
        if (!periodTag.empty() && itsPeriodCalibrations.is_object() &&
            itsPeriodCalibrations.contains(periodTag) && itsPeriodCalibrations[periodTag].is_object()) {
            const auto periodMcCalib = itsPeriodCalibrations[periodTag].value("mc", GeneralHelper::Json::object());
            if (periodMcCalib.is_object() && !periodMcCalib.empty()) {
                itsMcCalib = periodMcCalib;
                itsMcCalibSource = "periods." + periodTag + ".mc";
            }
        }
    }
    if (itsMcCalib.contains("signal_parameters") && itsMcCalib["signal_parameters"].is_array()) {
        out.calibratedItsMcSignalParameters = itsMcCalib["signal_parameters"].get<std::vector<double>>();
    }
    out.calibratedItsMcRelativeResolution = GetD(itsMcCalib, "relative_resolution",
                                                 GetD(itsCalib, "relative_resolution",
                                                      out.calibratedItsMcRelativeResolution));
    if (out.useCalibratedItsNsigma) {
        std::cout << "[Info] Acceptance ITS nSigma calibration source: " << itsMcCalibSource << std::endl;
    }
    out.additionalDataSelectionGeneral = GetS(selection, "additional_data_selection_general", "");
    out.additionalDataSelection = GetS(profile, "additional_data_selection", "");
    out.centralitySelection = GetS(profile, "centrality_selection", "");
    const bool checksEnabled = checks.value("enabled", false);
    out.onTheFlyChecksEnabled = checksEnabled && onFlyChecks.value("enable", false);
    out.enableOneBinQa = false;
    out.saveChecksPdf = checks.value("save_pdf", false);
    out.saveOnTheFlyQaTree = onFlyChecks.value("save_hypertriton_qa_tree", false);
    out.onTheFlyQaTreeMaxEntriesPerBin = onFlyChecks.value("qa_tree_max_entries_per_bin", -1LL);
    if (onFlyChecks.contains("qa_tree_skip_labels") && onFlyChecks["qa_tree_skip_labels"].is_array()) {
        out.onTheFlyQaTreeSkipLabels = onFlyChecks["qa_tree_skip_labels"].get<std::vector<std::string>>();
    }
    out.saveResultsToPdf = execution.value("save_results_to_pdf", false);
    out.mcClosureTest = execution.value("mc_closure_test", false);
    out.onTheFlyMassWindowNSigmas = onFlyChecks.value("nsigmas_mass_window", 0.0);
    if (onFlyChecks.contains("variables") && onFlyChecks["variables"].is_array()) {
        out.onTheFlyVariables = onFlyChecks["variables"].get<std::vector<std::string>>();
    }
    if (onFlyChecks.contains("variables") && onFlyChecks["variables"].is_array()) {
        out.oneBinQaColumns = onFlyChecks["variables"].get<std::vector<std::string>>();
    } else if (checksGeneral.contains("variables") && checksGeneral["variables"].is_array()) {
        out.oneBinQaColumns = checksGeneral["variables"].get<std::vector<std::string>>();
    } else if (checksGeneral.contains("varpool") && checksGeneral["varpool"].is_array()) {
        out.oneBinQaColumns = checksGeneral["varpool"].get<std::vector<std::string>>();
    }

    const auto pairsJson = onFlyChecks.value("hist2d_pairs", GeneralHelper::Json::array());
    if (pairsJson.is_array()) {
        for (const auto &row : pairsJson) {
            if (!row.is_array() || row.size() < 2) continue;
            if (!row[0].is_string() || !row[1].is_string()) continue;
            out.oneBinQaPairs.push_back(Hist2DPair{row[0].get<std::string>(), row[1].get<std::string>()});
        }
    }

    const auto axisPool = checksGeneral.value("axis_pool", GeneralHelper::Json::object());
    if (axisPool.is_object()) {
        for (auto it = axisPool.begin(); it != axisPool.end(); ++it) {
            if (!it.value().is_object()) continue;
            AxisSpec ax;
            ax.nBins = it.value().value("nbins", 80);
            ax.min = it.value().value("min", 0.0);
            ax.max = it.value().value("max", 1.0);
            ax.title = it.value().value("title", it.key());
            out.oneBinQaAxisPool[it.key()] = ax;
        }
    }
    if (commonBinning.contains("pt_bins") && commonBinning["pt_bins"].is_array()) {
        out.ptBins = commonBinning["pt_bins"].get<std::vector<double>>();
    }
    if (commonBinning.contains("ct_bins_by_pt") && commonBinning["ct_bins_by_pt"].is_array()) {
        out.ctBinsByPt = commonBinning["ct_bins_by_pt"].get<std::vector<std::vector<double>>>();
    }
    if (commonBinning.contains("rad_bins") && commonBinning["rad_bins"].is_array()) {
        out.radBins = commonBinning["rad_bins"].get<std::vector<double>>();
    }
    if (commonBinning.contains("ct_bins_by_rad") && commonBinning["ct_bins_by_rad"].is_array()) {
        out.ctBinsByRad = commonBinning["ct_bins_by_rad"].get<std::vector<std::vector<double>>>();
    }
    out.addAbsorptionCorrectionPtCt = profile.value("add_absorption_correction", false);
    out.mcFileForAcceptance = GetS(path, "mc_path", "");
    out.eventSignalLossFile = GetS(path, "event_signal_loss_file", "");
    out.eventSignalLossMethod = NormalizeEventSignalLossMethod(GetS(analysis, "event_signal_loss_method", "multiplicity"));
    if (commonBinning.contains("cen_bins") && commonBinning["cen_bins"].is_array()) {
        out.cenBins = commonBinning["cen_bins"].get<std::vector<double>>();
    }
    if (commonBinning.contains("related_multiplicity_center") && commonBinning["related_multiplicity_center"].is_array()) {
        out.relatedMultiplicityCenter = commonBinning["related_multiplicity_center"].get<std::vector<double>>();
    }
    if (commonBinning.contains("related_multiplicity_uncertainty") && commonBinning["related_multiplicity_uncertainty"].is_array()) {
        out.relatedMultiplicityUncertainty = commonBinning["related_multiplicity_uncertainty"].get<std::vector<double>>();
    }
    if (commonBinning.contains("pt_bins_by_centrality") && commonBinning["pt_bins_by_centrality"].is_array()) {
        out.ptBinsByCentrality = commonBinning["pt_bins_by_centrality"].get<std::vector<std::vector<double>>>();
    }
    const auto mcAccCentOverrides = corrections.value("mc_acceptance_centrality_overrides",
                                                      GeneralHelper::Json::object());
    out.useSpectrumMcCentralityOverrides = mcAccCentOverrides.value("enable", false);
    if (out.useSpectrumMcCentralityOverrides &&
        mcAccCentOverrides.contains("ranges") &&
        mcAccCentOverrides["ranges"].is_array()) {
        for (const auto &row : mcAccCentOverrides["ranges"]) {
            if (!row.is_object()) continue;
            if (!row.contains("target") || !row.contains("source")) continue;
            if (!row["target"].is_array() || !row["source"].is_array()) continue;
            if (row["target"].size() < 2 || row["source"].size() < 2) continue;
            BinningCorrectionConfig::SpectrumMcCentralityOverride ov;
            ov.targetMin = row["target"][0].get<double>();
            ov.targetMax = row["target"][1].get<double>();
            ov.sourceMin = row["source"][0].get<double>();
            ov.sourceMax = row["source"][1].get<double>();
            if (ov.targetMax > ov.targetMin && ov.sourceMax > ov.sourceMin) {
                out.spectrumMcCentralityOverrides.push_back(ov);
            }
        }
    }
    if (out.spectrumMcCentralityOverrides.empty()) {
        out.useSpectrumMcCentralityOverrides = false;
    }
    if (IsCombinePeriodEnabled(cfg)) {
        const auto commonPeriods = common.value("periods", GeneralHelper::Json::array());
        if (commonPeriods.is_array() && !commonPeriods.empty()) {
            out.mcFilesForAcceptance.clear();
            for (const auto &period : commonPeriods) {
                if (!period.is_object()) continue;
                const std::string mcPath = GetS(period, "mc_path", "");
                if (mcPath.empty()) continue;
                out.mcFilesForAcceptance.push_back(mcPath);
                auto periodItsMcCalib = itsMcCalib;
                const std::string periodTag = GetS(period, "tag", "");
                if (!periodTag.empty() && itsPeriodCalibrations.is_object() &&
                    itsPeriodCalibrations.contains(periodTag) && itsPeriodCalibrations[periodTag].is_object()) {
                    const auto candidate = itsPeriodCalibrations[periodTag].value("mc", GeneralHelper::Json::object());
                    if (candidate.is_object() && !candidate.empty()) periodItsMcCalib = candidate;
                }
                out.calibratedItsMcSignalParametersByFile.push_back(
                    periodItsMcCalib.value("signal_parameters", out.calibratedItsMcSignalParameters));
                out.calibratedItsMcRelativeResolutionByFile.push_back(
                    GetD(periodItsMcCalib, "relative_resolution", out.calibratedItsMcRelativeResolution));
                if (out.useCalibratedItsNsigma) {
                    std::cout << "[Info] Merged acceptance ITS nSigma calibration source: periods."
                              << periodTag << ".mc" << std::endl;
                }
            }
            if (!out.mcFilesForAcceptance.empty()) {
                const double globalCmin = !out.cenBins.empty() ? out.cenBins.front() : 0.0;
                const double globalCmax = !out.cenBins.empty() ? out.cenBins.back() : 100.0;
                for (const auto &kv : GetPeriodEventWeights(cfg, globalCmin, globalCmax)) {
                    out.mcFileWeights.push_back(kv.second);
                }
                if (out.mcFileWeights.size() != out.mcFilesForAcceptance.size()) {
                    out.mcFileWeights.assign(out.mcFilesForAcceptance.size(),
                                             1.0 / static_cast<double>(out.mcFilesForAcceptance.size()));
                }
                if (out.cenBins.size() >= 2) {
                    for (size_t ic = 0; ic + 1 < out.cenBins.size(); ++ic) {
                        std::vector<double> weights;
                        for (const auto &kv : GetPeriodEventWeights(cfg, out.cenBins[ic], out.cenBins[ic + 1])) {
                            weights.push_back(kv.second);
                        }
                        if (weights.size() != out.mcFilesForAcceptance.size()) {
                            weights.assign(out.mcFilesForAcceptance.size(),
                                           1.0 / static_cast<double>(out.mcFilesForAcceptance.size()));
                        }
                        out.mcFileWeightsByCentrality.push_back(std::move(weights));
                    }
                }
            }
        }
    }
    if (profile.contains("data_selection_topology") && profile["data_selection_topology"].is_array()) {
        out.topologySelectionsByCentrality.clear();
        for (const auto &row : profile["data_selection_topology"]) {
            std::vector<std::string> rowSelections;
            if (row.is_array()) {
                for (const auto &cell : row) {
                    rowSelections.push_back(cell.is_string() ? cell.get<std::string>() : std::string{});
                }
            }
            out.topologySelectionsByCentrality.push_back(std::move(rowSelections));
        }
    }
    if (params.contains("add_event_signal_loss_cen_pt") && params["add_event_signal_loss_cen_pt"].is_array()) {
        out.addEventSignalLossCenPt = params["add_event_signal_loss_cen_pt"].get<std::vector<bool>>();
    }
    out.mcFileForAbsorption = GetS(path, "mc_file_for_absorption", "");
    out.originalCtaoAbsorption = GetD(params, "original_ctao_absorption", out.originalCtaoAbsorption);

    const bool doSystExec = execution.value("do_systematics", false);
    out.doSystematics = doSystExec && mode != "topology_spectrum";
    out.randomSeed = GetI(syst, "random_seed", out.randomSeed);
    out.systNtrails = GetI(syst, "syst_ntrails", out.systNtrails);
    out.nTrailsForIntegralSyst = GetI(syst, "n_trails_for_integral_syst", out.nTrailsForIntegralSyst);
    out.nCombinationsForIntegralSystExtrapolation =
        GetI(syst, "n_combinations_for_integral_syst_extrapolation", out.nCombinationsForIntegralSystExtrapolation);
    out.nBinsForFit = GetI(syst, "n_bins_for_fit", out.nBinsForFit);
    out.systBdtScoreNPoints = GetI(syst, "syst_bdt_score_npoints", out.systBdtScoreNPoints);
    out.systThrChi2Ndf = GetD(syst, "syst_thrashold_chi2ndf", out.systThrChi2Ndf);
    out.systThrSignificance = GetD(syst, "syst_thrashold_significance", out.systThrSignificance);
    if (syst.contains("syst_bkg_funcs") && syst["syst_bkg_funcs"].is_array()) {
        out.systBkgFuncs = syst["syst_bkg_funcs"].get<std::vector<std::string>>();
    }
    if (syst.contains("syst_signal_funcs") && syst["syst_signal_funcs"].is_array()) {
        out.systSigFuncs = syst["syst_signal_funcs"].get<std::vector<std::string>>();
    }
    if (syst.contains("syst_absorption_files") && syst["syst_absorption_files"].is_array()) {
        out.systAbsorptionFiles = syst["syst_absorption_files"].get<std::vector<std::string>>();
    }
    if (syst.contains("syst_absorption_file_labels") && syst["syst_absorption_file_labels"].is_array()) {
        out.systAbsorptionFileLabels = syst["syst_absorption_file_labels"].get<std::vector<std::string>>();
    }
    out.absorptionLength = GetD(syst, "absorption_length", out.absorptionLength);
    out.integralFitFunc = GetS(fit, "integral_fit_func", out.integralFitFunc);
    out.integralFitFuncByCentrality =
        ParseCentralityStringMap(fit.value("integral_fit_func_by_centrality", GeneralHelper::Json::object()));
    if (syst.contains("integral_fit_funcs") && syst["integral_fit_funcs"].is_array()) {
        out.integralFitFuncs = syst["integral_fit_funcs"].get<std::vector<std::string>>();
    }
    if (out.integralFitFuncs.empty()) out.integralFitFuncs.push_back(out.integralFitFunc);
    out.integralFitFuncsByCentrality =
        ParseCentralityStringVectorMap(syst.value("integral_fit_funcs_by_centrality", GeneralHelper::Json::object()));
    out.rejectIntegralFitFuncByChi2 = syst.value("reject_integral_fit_func_by_chi2", out.rejectIntegralFitFuncByChi2);
    out.integralFitFuncMaxChi2Ndf = GetD(syst, "integral_fit_func_max_chi2ndf", out.integralFitFuncMaxChi2Ndf);
    out.integralFitFuncFallbackFraction =
        GetD(syst, "integral_fit_func_fallback_fraction", out.integralFitFuncFallbackFraction);
    out.integralGaussFitMaxChi2Ndf =
        GetD(syst, "integral_gauss_fit_max_chi2ndf", out.integralGaussFitMaxChi2Ndf);
    out.perPtBinGaussFitMaxChi2Ndf =
        GetD(syst, "per_ptbin_gauss_fit_max_chi2ndf", out.perPtBinGaussFitMaxChi2Ndf);
    out.integralExtrapToyMaxChi2Ndf =
        GetD(syst, "integral_extrap_toy_max_chi2ndf", out.integralExtrapToyMaxChi2Ndf);
    out.integralStatFitCovMaxFraction =
        GetD(syst, "integral_stat_fitcov_max_fraction", out.integralStatFitCovMaxFraction);
    if (syst.contains("integral_fit_range") && syst["integral_fit_range"].is_array() &&
        syst["integral_fit_range"].size() >= 2) {
        out.integralFitRangeMin = syst["integral_fit_range"][0].get<double>();
        out.integralFitRangeMax = syst["integral_fit_range"][1].get<double>();
    }
    if (syst.contains("integrated_yield_range") && syst["integrated_yield_range"].is_array() &&
        syst["integrated_yield_range"].size() >= 2) {
        out.integratedYieldRangeMin = syst["integrated_yield_range"][0].get<double>();
        out.integratedYieldRangeMax = syst["integrated_yield_range"][1].get<double>();
    }
    out.integralLowPtMaxFactor =
        GetD(syst, "integral_lowpt_max_factor", out.integralLowPtMaxFactor);
    out.integralFitUseMinosErrors =
        syst.value("integral_fit_use_minos_errors", out.integralFitUseMinosErrors);
    out.integralFitParameters = ParseSpectrumFitParameterConfigs(fit.value("integral_fit_parameters", GeneralHelper::Json::object()));
    auto systIntegralFitParameters =
        ParseSpectrumFitParameterConfigs(syst.value("integral_fit_parameters", GeneralHelper::Json::object()));
    for (auto &kv : systIntegralFitParameters) {
        out.integralFitParameters[kv.first] = std::move(kv.second);
    }
    out.integralFitParametersByCentrality =
        ParseSpectrumFitParameterConfigsByCentrality(fit.value("integral_fit_parameters_by_centrality", GeneralHelper::Json::object()));
    auto systIntegralFitParametersByCentrality =
        ParseSpectrumFitParameterConfigsByCentrality(syst.value("integral_fit_parameters_by_centrality", GeneralHelper::Json::object()));
    for (auto &centKv : systIntegralFitParametersByCentrality) {
        auto &dst = out.integralFitParametersByCentrality[centKv.first];
        for (auto &funcKv : centKv.second) dst[funcKv.first] = std::move(funcKv.second);
    }
    out.integralFitFixByCentrality =
        ParseCentralityBoolMap(fit.value("integral_fit_fix_parameters_by_centrality",
                                         params.value("integral_fit_fix_parameters_by_centrality",
                                                      GeneralHelper::Json::object())));
    out.branchingRatio = GetD(params, "branching_ratio", out.branchingRatio);
    out.branchingRatioFractionalUncertainty =
        GetD(params, "branching_ratio_fractional_uncertainty",
             GetD(syst, "branching_ratio_fractional_uncertainty", out.branchingRatioFractionalUncertainty));
    out.deltaRap = GetD(params, "delta_rap", out.deltaRap);

    out.fitCfg.massMin = GetD(params, "mass_min", 2.96);
    out.fitCfg.massMax = GetD(params, "mass_max", 3.04);
    out.fitCfg.sigmaRangeMcToData = params.value("sigma_range_mc_to_data", std::vector<double>{1.0, 1.5});
    out.fitCfg.nBinsMcFrame = params.value("mass_nbins_mc", out.fitCfg.nBinsMcFrame);
    out.fitCfg.nBinsDataFrame = params.value("mass_nbins_data", out.fitCfg.nBinsDataFrame);
    out.fitCfg.useBinnedDataFit = params.value("mass_fit_use_binned_data", out.fitCfg.useBinnedDataFit);
    out.fitCfg.prefitSidebands = params.value("mass_fit_prefit_sidebands", out.fitCfg.prefitSidebands);
    out.fitCfg.sidebandExclusionSigma = GetD(params, "mass_fit_sideband_exclusion_sigma", out.fitCfg.sidebandExclusionSigma);

    out.plotLabels.usePerformance = tags.value("use_performance", false);
    out.plotLabels.performanceLabel = GetS(tags, "performance_label", "");
    out.plotLabels.period = GetS(tags, "period", "");
    out.plotLabels.periodMark = GetS(tags, "period_mark", "");
    out.plotLabels.collisionSystem = GetS(tags, "collision_system", "");
    out.plotLabels.collisionEnergy = GetS(tags, "collision_energy", "");

    std::string periodTag;
    if (IsCombinePeriodEnabled(cfg)) {
        const auto commonPeriods = common.value("periods", GeneralHelper::Json::array());
        periodTag = (commonPeriods.is_array() && !commonPeriods.empty()) ? BuildCombinedPeriodTag(cfg) : "combined_period";
        out.plotLabels.period = periodTag;
        out.plotLabels.periodMark.clear();
    } else {
        const std::string period = GetS(tags, "period", "period");
        const std::string periodMark = GetS(tags, "period_mark", "mark");
        periodTag = period + "_" + periodMark;
    }
    const std::string outputBase = GetS(path, "output_dir", "./Outputs");
    const bool flatCombinedOutput = IsCombinePeriodEnabled(cfg) &&
                                    execution.value("flat_combined_output", false);
    const std::string outputDir = flatCombinedOutput
                                      ? outputBase + "/" + mode + "/" + out.isMatter
                                      : outputBase + "/" + periodTag + "/" + mode + "/" + out.isMatter;
    out.outputRoot = outputDir + "/spectrum.root";
    out.onTheFlyChecksRoot = outputDir + "/Checks_hypertriton/checks_hypertriton.root";
    out.onTheFlyChecksPdfDir = outputDir + "/Checks_hypertriton";

    if (out.onTheFlyVariables.empty()) {
        out.onTheFlyVariables = out.oneBinQaColumns;
    }
    if (out.onTheFlyChecksEnabled && out.onTheFlyMassWindowNSigmas > 0.0) {
        const std::string massCol = "fMassH3L";
        if (std::find(out.oneBinQaColumns.begin(), out.oneBinQaColumns.end(), massCol) == out.oneBinQaColumns.end()) {
            out.oneBinQaColumns.push_back(massCol);
        }
    }
    return out;
}


} // namespace
} // namespace UnifiedAnalysis
