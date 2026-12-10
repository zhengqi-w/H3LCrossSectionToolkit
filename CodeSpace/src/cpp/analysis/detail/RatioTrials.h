#pragma once

#include "Dependencies.h"
#include "RunState.h"
#include "SpectrumWorkflow.h"

namespace UnifiedAnalysis { namespace {

BinPlan PlanWithSnapshotMatterSuffix(BinPlan plan, const std::string &suffix) {
    if (suffix.empty()) return plan;
    for (auto &item : plan.items) {
        item.snapshotDataPath = InsertSuffixBeforeExtension(item.snapshotDataPath, suffix, ".root");
        item.snapshotMcPath = InsertSuffixBeforeExtension(item.snapshotMcPath, suffix, ".root");
    }
    return plan;
}

const GeneralHelper::Json *RatioChargeInputsFromConfig(const GeneralHelper::Json &cfg) {
    const auto analysis = cfg.find("analysis");
    if (analysis == cfg.end() || !analysis->is_object()) return nullptr;
    const auto spectrum = analysis->find("bdt_spectrum");
    if (spectrum == analysis->end() || !spectrum->is_object()) return nullptr;
    const auto inputs = spectrum->find("charge_inputs");
    if (inputs == spectrum->end()) return nullptr;

    const auto selection = analysis->value("selection", GeneralHelper::Json::object());
    if (NormalizeMatterTagForTask(GetS(selection, "is_matter", "both")) != "both" ||
        !selection.value("use_split_matter_antimatter", analysis->value("use_split_matter_antimatter", false))) {
        throw std::runtime_error("Ratio charge_inputs requires outer is_matter=both and use_split_matter_antimatter=true");
    }
    if (!inputs->is_object())
        throw std::runtime_error("Ratio charge_inputs must contain matter and antimatter path mappings");
    for (const auto *state : {"matter", "antimatter"}) {
        const auto charge = inputs->find(state);
        if (charge == inputs->end() || !charge->is_object())
            throw std::runtime_error(std::string("Ratio charge_inputs missing mapping for ") + state);
        for (const auto *key : {"snapshot_dir", "model_dir", "wp_dir", "qa_dir"}) {
            const auto value = charge->find(key);
            if (value == charge->end() || !value->is_string() || value->get<std::string>().empty() ||
                !std::filesystem::path(value->get<std::string>()).is_absolute()) {
                throw std::runtime_error(std::string("Ratio charge_inputs requires a nonempty absolute ") + state + "." + key);
            }
        }
    }
    return &*inputs;
}

GeneralHelper::Json ConfigForMatterState(GeneralHelper::Json cfg, const std::string &state, bool ratioMode) {
    // Validate both charge mappings before applying either one; a missing
    // species must never fall back to the outer or opposite-charge paths.
    const auto *chargeInputs = RatioChargeInputsFromConfig(cfg);
    if (chargeInputs && (state == "matter" || state == "antimatter")) {
        const auto chargePaths = chargeInputs->at(state);
        for (const auto *key : {"snapshot_dir", "model_dir", "wp_dir", "qa_dir"})
            cfg["common"]["path"][key] = chargePaths.at(key);
    }
    if (!cfg.contains("analysis") || !cfg["analysis"].is_object()) cfg["analysis"] = GeneralHelper::Json::object();
    if (!cfg["analysis"].contains("selection") || !cfg["analysis"]["selection"].is_object()) {
        cfg["analysis"]["selection"] = GeneralHelper::Json::object();
    }
    cfg["analysis"]["selection"]["is_matter"] = state;
    if (!cfg["analysis"].contains("bdt_spectrum") || !cfg["analysis"]["bdt_spectrum"].is_object()) {
        cfg["analysis"]["bdt_spectrum"] = GeneralHelper::Json::object();
    }
    cfg["analysis"]["bdt_spectrum"]["process_matter_antimatter_ratio"] = ratioMode;
    if (!cfg["analysis"].contains("mode_profiles") || !cfg["analysis"]["mode_profiles"].is_object()) {
        cfg["analysis"]["mode_profiles"] = GeneralHelper::Json::object();
    }
    if (!cfg["analysis"]["mode_profiles"].contains("bdt_spectrum") ||
        !cfg["analysis"]["mode_profiles"]["bdt_spectrum"].is_object()) {
        cfg["analysis"]["mode_profiles"]["bdt_spectrum"] = GeneralHelper::Json::object();
    }
    cfg["analysis"]["mode_profiles"]["bdt_spectrum"]["process_matter_antimatter_ratio"] = ratioMode;
    return cfg;
}

BinPlan PlanForRatioMatterState(const BinPlan &plan, const GeneralHelper::Json &sourceCfg,
                              const GeneralHelper::Json &stateCfg) {
    auto out = PlanWithSnapshotMatterSuffix(plan, MatterSuffixFromConfig(stateCfg));
    if (!RatioChargeInputsFromConfig(sourceCfg)) return out;
    const auto &paths = stateCfg.at("common").at("path");
    const auto snapshotDir = ResolveCombinedPath(stateCfg, paths.at("snapshot_dir").get<std::string>(), true);
    for (auto &item : out.items) {
        item.snapshotDataPath = (std::filesystem::path(snapshotDir) /
                                 std::filesystem::path(item.snapshotDataPath).filename()).string();
        item.snapshotMcPath = (std::filesystem::path(snapshotDir) /
                               std::filesystem::path(item.snapshotMcPath).filename()).string();
    }
    return out;
}

double DrawGaussianToyDistribution(TH1D *hist,
                                   double nominal,
                                   double statSigma,
                                   double gaussMaxChi2Ndf,
                                   const std::string &canvasName,
                                   const std::string &xTitle,
                                   const std::string &label,
                                   TDirectory *outDir,
                                   const std::filesystem::path &pdfDir,
                                   bool signedDomain = false);

using RatioTrialMap = std::map<std::string, double>;

struct RatioPol0TrialResult {
    double sigma{0.0};
    RatioTrialMap valuesByKey;
};

struct RatioAbsorptionPol0Result {
    double sigma{0.0};
    RatioTrialMap valuesByLabel;
};

RatioTrialMap BuildPairedRatioTrials(const RatioCapturedBin &matter,
                                     const RatioCapturedBin &antimatter) {
    std::unordered_map<std::string, double> antiByVariation;
    const size_t nAnti = std::min(antimatter.trialVariationKeys.size(),
                                  antimatter.acceptedCorrValuesByTrial.size());
    for (size_t i = 0; i < nAnti; ++i) {
        const auto &key = antimatter.trialVariationKeys[i];
        const double value = antimatter.acceptedCorrValuesByTrial[i];
        if (key.empty() || !(value > 0.0) || !std::isfinite(value)) continue;
        antiByVariation[key] = value;
    }

    RatioTrialMap ratios;
    const size_t nMatter = std::min(matter.trialVariationKeys.size(),
                                    matter.acceptedCorrValuesByTrial.size());
    for (size_t i = 0; i < nMatter; ++i) {
        const auto &key = matter.trialVariationKeys[i];
        const double value = matter.acceptedCorrValuesByTrial[i];
        if (key.empty() || !(value > 0.0) || !std::isfinite(value)) continue;
        auto it = antiByVariation.find(key);
        if (it == antiByVariation.end() || !(it->second > 0.0)) continue;
        const double ratio = it->second / value;
        if (ratio > 0.0 && std::isfinite(ratio)) ratios[key] = ratio;
    }
    return ratios;
}

std::unique_ptr<TH1D> MakeValueDistribution(const std::string &name,
                                            const std::string &xTitle,
                                            const std::vector<double> &values,
                                            double nominal,
                                            double statSigma,
                                            bool signedDomain = false) {
    double low = nominal;
    double high = nominal;
    const double statAbs = std::abs(statSigma);
    if (std::isfinite(nominal) && std::isfinite(statAbs) && statAbs > 0.0) {
        low = signedDomain ? nominal - 5.0 * statAbs : std::max(0.0, nominal - 5.0 * statAbs);
        high = nominal + 5.0 * statAbs;
    } else {
        for (double value : values) {
            if (!std::isfinite(value)) continue;
            low = std::min(low, value);
            high = std::max(high, value);
        }
        double span = high - low;
        if (!(span > 0.0) || !std::isfinite(span)) span = std::max(1e-6, std::abs(nominal) * 0.02);
        low = signedDomain ? low - 0.10 * span : std::max(0.0, low - 0.10 * span);
        high += 0.10 * span;
    }
    double span = high - low;
    if (!(span > 0.0) || !std::isfinite(span)) span = std::max(1e-6, std::abs(nominal) * 0.02);
    if (!(high > low)) high = low + std::max(1e-6, span);
    const int nBins = std::clamp(static_cast<int>(4.0 * std::sqrt(std::max<size_t>(1, values.size()))), 20, 100);
    auto hist = std::make_unique<TH1D>(name.c_str(), (";" + xTitle + ";Entries").c_str(), nBins, low, high);
    hist->SetDirectory(nullptr);
    hist->SetStats(false);
    for (double value : values) {
        if (std::isfinite(value) && (signedDomain || value > 0.0)) hist->Fill(value);
    }
    return hist;
}

std::vector<RatioTrialMap> DrawPairedRatioPerPtQA(
    TH1D *hRatio,
    TH1D *hRatioSelectionSys,
    const RatioCapturedGroup &matter,
    const RatioCapturedGroup &antimatter,
    double gaussMaxChi2Ndf,
    const std::string &group,
    TDirectory *outDir,
    const std::filesystem::path &pdfDir) {
    std::vector<RatioTrialMap> pairedByBin;
    if (!hRatio || !hRatioSelectionSys || !outDir) return pairedByBin;
    const size_t nBins = std::min({matter.bins.size(), antimatter.bins.size(),
                                   static_cast<size_t>(hRatio->GetNbinsX())});
    pairedByBin.resize(static_cast<size_t>(hRatio->GetNbinsX()));
    for (size_t i = 0; i < nBins; ++i) {
        auto valuesByKey = BuildPairedRatioTrials(matter.bins[i], antimatter.bins[i]);
        pairedByBin[i] = valuesByKey;
        const int ib = static_cast<int>(i + 1);
        const double nominal = hRatio->GetBinContent(ib);
        const double x1 = hRatio->GetXaxis()->GetBinLowEdge(ib);
        const double x2 = hRatio->GetXaxis()->GetBinUpEdge(ib);
        if (!(nominal > 0.0) || valuesByKey.empty()) {
            std::cerr << "[Warn] Ratio: no jointly accepted matter/antimatter trials for "
                      << group << ", " << x1 << " < pT < " << x2 << std::endl;
            continue;
        }
        const std::string ptTag = "pt_" + SanitizeName(FormatTitleNumber(x1)) + "_" +
                                  SanitizeName(FormatTitleNumber(x2));
        std::vector<double> values;
        values.reserve(valuesByKey.size());
        for (const auto &entry : valuesByKey) values.push_back(entry.second);
        auto hist = MakeValueDistribution("h_matter_antimatter_ratio_trails_" + SanitizeName(group) + "_" + ptTag,
                                          "Antimatter / matter",
                                          values,
                                          nominal,
                                          hRatio->GetBinError(ib));
        const double sigma = DrawGaussianToyDistribution(
            hist.get(), nominal, hRatio->GetBinError(ib), gaussMaxChi2Ndf,
            "c_matter_antimatter_ratio_trails_" + SanitizeName(group) + "_" + ptTag,
            "Antimatter / matter",
            group + Form(", %.2g < #it{p}_{T} < %.2g, paired trials", x1, x2),
            outDir, pdfDir);
        hRatioSelectionSys->SetBinContent(ib, sigma);
        hRatioSelectionSys->SetBinError(ib, sigma);
    }
    return pairedByBin;
}

RatioPol0TrialResult DrawPairedRatioPol0QA(TH1D *hRatio,
                                          TF1 *pol0,
                                          const std::vector<RatioTrialMap> &pairedByBin,
                                          double gaussMaxChi2Ndf,
                                          const std::string &group,
                                          TDirectory *outDir,
                                          const std::filesystem::path &pdfDir) {
    RatioPol0TrialResult result;
    if (!hRatio || !pol0 || !outDir) return result;
    RatioTrialMap commonKeys;
    int populatedBins = 0;
    for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
        const size_t idx = static_cast<size_t>(ib - 1);
        if (!(hRatio->GetBinContent(ib) > 0.0) || idx >= pairedByBin.size() || pairedByBin[idx].empty()) continue;
        if (commonKeys.empty()) {
            commonKeys = pairedByBin[idx];
        } else {
            for (auto it = commonKeys.begin(); it != commonKeys.end();) {
                if (pairedByBin[idx].find(it->first) == pairedByBin[idx].end()) it = commonKeys.erase(it);
                else ++it;
            }
        }
        ++populatedBins;
    }
    if (populatedBins < 2 || commonKeys.empty()) {
        std::cerr << "[Warn] Ratio: insufficient paired full-spectrum trials for pol0 in "
                  << group << " (populated bins=" << populatedBins << ")" << std::endl;
        return result;
    }

    std::vector<double> pol0Values;
    pol0Values.reserve(commonKeys.size());
    auto hTrial = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatio->Clone("h_tmp_paired_ratio_pol0")));
    hTrial->SetDirectory(nullptr);
    int trialIndex = 0;
    for (const auto &common : commonKeys) {
        hTrial->Reset("ICES");
        for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
            const size_t idx = static_cast<size_t>(ib - 1);
            if (!(hRatio->GetBinContent(ib) > 0.0) || idx >= pairedByBin.size()) continue;
            const auto itValue = pairedByBin[idx].find(common.first);
            if (itValue == pairedByBin[idx].end()) continue;
            hTrial->SetBinContent(ib, itValue->second);
            hTrial->SetBinError(ib, std::max(1e-12, hRatio->GetBinError(ib)));
        }
        TF1 fit(("f_tmp_paired_ratio_pol0_" + std::to_string(trialIndex++)).c_str(), "pol0",
                hRatio->GetXaxis()->GetXmin(), hRatio->GetXaxis()->GetXmax());
        hTrial->Fit(&fit, "QI0");
        if (std::isfinite(fit.GetParameter(0)) && fit.GetParameter(0) > 0.0) {
            pol0Values.push_back(fit.GetParameter(0));
            result.valuesByKey[common.first] = fit.GetParameter(0);
        }
    }

    const double nominal = pol0->GetParameter(0);
    auto hist = MakeValueDistribution("h_matter_antimatter_ratio_pol0_trails_" + SanitizeName(group),
                                      "pol0 antimatter / matter",
                                      pol0Values,
                                      nominal,
                                      std::abs(pol0->GetParError(0)));
    result.sigma = DrawGaussianToyDistribution(hist.get(), nominal, std::abs(pol0->GetParError(0)),
                                                gaussMaxChi2Ndf,
                                                "c_matter_antimatter_ratio_pol0_trails_" + SanitizeName(group),
                                                "pol0 antimatter / matter",
                                                group + " paired full-spectrum trials",
                                                outDir, pdfDir);
    return result;
}

} // namespace
} // namespace UnifiedAnalysis
