#pragma once

#include "ConfigParsing.h"

namespace UnifiedAnalysis { namespace {

std::string NormalizeWpFilename(std::string name) {
    const std::string kPrefix = "WorkingPoint_";
    const std::string kDoublePrefix = kPrefix + kPrefix;
    while (name.rfind(kDoublePrefix, 0) == 0) {
        name.erase(0, kPrefix.size());
    }
    if (!name.empty() && !(name.size() > 4 && name.substr(name.size() - 4) == ".txt")) {
        name += ".txt";
    }
    return name;
}

bool IsCombinePeriodEnabled(const GeneralHelper::Json &cfg) {
    const auto execution = cfg.value("execution", GeneralHelper::Json::object());
    return execution.value("combine_period", false);
}

std::string SanitizePeriodTag(std::string tag) {
    for (auto &c : tag) {
        const unsigned char uc = static_cast<unsigned char>(c);
        if (!std::isalnum(uc) && c != '_' && c != '-') c = '_';
    }
    return tag;
}

std::string BuildCombinedPeriodTag(const GeneralHelper::Json &cfg) {
    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto periods = common.value("periods", GeneralHelper::Json::array());
    std::string out;
    if (!periods.is_array()) return "combined_period";
    for (size_t ip = 0; ip < periods.size(); ++ip) {
        const auto &period = periods[ip];
        std::string tag = "period_" + std::to_string(ip);
        if (period.is_object()) tag = GetS(period, "tag", tag);
        tag = SanitizePeriodTag(tag);
        if (tag.empty()) continue;
        if (!out.empty()) out += "_";
        out += tag;
    }
    return out.empty() ? "combined_period" : out;
}

std::string CombinedTopDir(const std::string &path, const std::string &tag) {
    return (std::filesystem::path(path).parent_path() / tag).string();
}

std::string CombinedSubDir(const std::string &path, const std::string &tag) {
    const std::filesystem::path p(path);
    return (p.parent_path().parent_path() / tag / p.filename()).string();
}

std::string ResolveCombinedPath(const GeneralHelper::Json &cfg,
                                const std::string &path,
                                bool isTopDir) {
    if (path.empty() || !IsCombinePeriodEnabled(cfg)) return path;
    const auto execution = cfg.value("execution", GeneralHelper::Json::object());
    if (execution.value("flat_combined_output", false)) return path;
    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto periods = common.value("periods", GeneralHelper::Json::array());
    if (!periods.is_array() || periods.empty()) return path;
    const std::string tag = BuildCombinedPeriodTag(cfg);
    return isTopDir ? CombinedTopDir(path, tag) : CombinedSubDir(path, tag);
}

std::string NormalizeMatterTagForTask(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    std::replace(value.begin(), value.end(), '-', '_');
    if (value == "matter" || value == "m") return "matter";
    if (value == "antimatter" || value == "anti_matter" || value == "anti" || value == "a") return "antimatter";
    return "both";
}

std::string MatterSuffixFromConfig(const GeneralHelper::Json &cfg) {
    const auto analysis = cfg.value("analysis", GeneralHelper::Json::object());
    const auto selection = analysis.value("selection", GeneralHelper::Json::object());
    const bool enabled = selection.value("use_split_matter_antimatter",
                         analysis.value("use_split_matter_antimatter", false));
    if (!enabled) return std::string();
    const std::string tag = NormalizeMatterTagForTask(selection.value("is_matter", std::string("both")));
    if (tag == "matter" || tag == "antimatter") return "_" + tag;
    return std::string();
}

std::string InsertSuffixBeforeExtension(std::string name, const std::string &suffix, const std::string &ext) {
    if (suffix.empty() || name.empty()) return name;
    if (name.size() >= ext.size() && name.substr(name.size() - ext.size()) == ext) {
        name.insert(name.size() - ext.size(), suffix);
    } else {
        name += suffix;
    }
    return name;
}

std::string ResolveWpFile(const GeneralHelper::Json &cfg, const std::string &mode) {
    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto path = common.value("path", GeneralHelper::Json::object());
    const auto wpFiles = common.value("wp_files", GeneralHelper::Json::object());
    const std::string wpDir = ResolveCombinedPath(cfg, GetS(path, "wp_dir", ""), false);
    if (wpDir.empty()) return std::string();
    const std::string matterSuffix = MatterSuffixFromConfig(cfg);

    const std::string wpFilename = NormalizeWpFilename(GetS(wpFiles, mode.c_str(), ""));
    if (!wpFilename.empty()) {
        return (std::filesystem::path(wpDir) / InsertSuffixBeforeExtension(wpFilename, matterSuffix, ".txt")).string();
    }

    if (mode == "bdt_spectrum") {
        const std::filesystem::path testPath = std::filesystem::path(wpDir) / InsertSuffixBeforeExtension("WorkingPoint_SpectrumTest.txt", matterSuffix, ".txt");
        const std::filesystem::path allPath = std::filesystem::path(wpDir) / InsertSuffixBeforeExtension("WorkingPoint_Spectrum_AllCent.txt", matterSuffix, ".txt");
        return std::filesystem::exists(testPath) ? testPath.string() : allPath.string();
    }
    if (mode == "ct_single") {
        return (std::filesystem::path(wpDir) / InsertSuffixBeforeExtension("WorkingPoint_CtSingle.txt", matterSuffix, ".txt")).string();
    }
    if (mode == "pt_ct") {
        return (std::filesystem::path(wpDir) / InsertSuffixBeforeExtension("WorkingPoint_Crosssection_CustomV0s.txt", matterSuffix, ".txt")).string();
    }
    if (mode == "rad_ct") {
        return (std::filesystem::path(wpDir) / InsertSuffixBeforeExtension("WorkingPoint_RadCt.txt", matterSuffix, ".txt")).string();
    }
    return std::string();
}

std::string ResolveScoreEffDir(const GeneralHelper::Json &cfg, const std::string &mode) {
    (void)mode;
    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto path = common.value("path", GeneralHelper::Json::object());
    return ResolveCombinedPath(cfg, GetS(path, "wp_dir", ""), false);
}

double GetNEvents(const GeneralHelper::Json &cfg, double cenMin, double cenMax) {
    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto path = common.value("path", GeneralHelper::Json::object());
    const auto periods = common.value("periods", GeneralHelper::Json::array());
    const auto eventHist = common.value("event_hist", GeneralHelper::Json::object());
    const std::string histPath = GetS(eventHist, "n_events_hist", "");
    if (histPath.empty()) return 0.0;

    std::vector<std::string> files;
    if (IsCombinePeriodEnabled(cfg) && periods.is_array() && !periods.empty()) {
        for (const auto &period : periods) {
            if (!period.is_object()) continue;
            const std::string fp = GetS(period, "analysisresults_path", "");
            if (!fp.empty()) files.push_back(fp);
        }
    }
    if (files.empty()) {
        const std::string filePath = GetS(path, "analysisresults_path", "");
        if (!filePath.empty()) files.push_back(filePath);
    }

    double sum = 0.0;
    for (const auto &filePath : files) {
        TFile f(filePath.c_str(), "READ");
        if (f.IsZombie()) continue;
        TH1 *h = dynamic_cast<TH1 *>(f.Get(histPath.c_str()));
        if (!h) continue;
        const int bmin = h->GetXaxis()->FindBin(cenMin + 1e-3);
        const int bmax = h->GetXaxis()->FindBin(cenMax - 1e-3);
        sum += h->Integral(bmin, bmax);
    }
    return sum;
}

std::vector<std::pair<std::string, double>> GetPeriodEventWeights(const GeneralHelper::Json &cfg,
                                                                  double cenMin,
                                                                  double cenMax) {
    std::vector<std::pair<std::string, double>> out;
    if (!IsCombinePeriodEnabled(cfg)) return out;
    const auto common = cfg.value("common", GeneralHelper::Json::object());
    const auto periods = common.value("periods", GeneralHelper::Json::array());
    const auto eventHist = common.value("event_hist", GeneralHelper::Json::object());
    const std::string histPath = GetS(eventHist, "n_events_hist", "");
    if (!periods.is_array() || periods.empty() || histPath.empty()) return out;

    double total = 0.0;
    for (size_t ip = 0; ip < periods.size(); ++ip) {
        const auto &period = periods[ip];
        if (!period.is_object()) continue;
        const std::string tag = GetS(period, "tag", "period_" + std::to_string(ip));
        const std::string filePath = GetS(period, "analysisresults_path", "");
        double count = 0.0;
        if (!filePath.empty()) {
            TFile f(filePath.c_str(), "READ");
            if (!f.IsZombie()) {
                TH1 *h = dynamic_cast<TH1 *>(f.Get(histPath.c_str()));
                if (h) {
                    const int bmin = h->GetXaxis()->FindBin(cenMin + 1e-3);
                    const int bmax = h->GetXaxis()->FindBin(cenMax - 1e-3);
                    count = h->Integral(bmin, bmax);
                }
            }
        }
        out.emplace_back(tag, count);
        total += count;
    }
    if (total > 0.0) {
        for (auto &kv : out) kv.second /= total;
    }
    return out;
}


} // namespace
} // namespace UnifiedAnalysis
