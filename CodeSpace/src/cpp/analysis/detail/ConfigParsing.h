#pragma once

#include "Dependencies.h"

namespace UnifiedAnalysis { namespace {

constexpr double kSpeedOfLightCmPerPs = 0.0299792458;

std::string GetS(const GeneralHelper::Json &j, const char *key, const std::string &def = "") {
    if (j.contains(key) && j[key].is_string()) return j[key].get<std::string>();
    return def;
}

double GetD(const GeneralHelper::Json &j, const char *key, double def = 0.0) {
    if (j.contains(key) && j[key].is_number()) return j[key].get<double>();
    return def;
}

int GetI(const GeneralHelper::Json &j, const char *key, int def = 0) {
    if (j.contains(key) && j[key].is_number_integer()) return j[key].get<int>();
    if (j.contains(key) && j[key].is_number()) return static_cast<int>(j[key].get<double>());
    return def;
}

std::string NormalizeEventSignalLossMethod(std::string method) {
    method.erase(std::remove_if(method.begin(), method.end(), [](unsigned char c) {
                     return c == '-' || c == '_' || std::isspace(c);
                 }),
                 method.end());
    std::transform(method.begin(), method.end(), method.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    if (method == "impact" || method == "impactparameter") return "impactparameter";
    return "multiplicity";
}

std::map<std::string, SpectrumFunctionConfig> ParseSpectrumFitParameterConfigs(const GeneralHelper::Json &j) {
    std::map<std::string, SpectrumFunctionConfig> out;
    if (!j.is_object()) return out;
    for (auto it = j.begin(); it != j.end(); ++it) {
        if (!it.value().is_object()) continue;
        SpectrumFunctionConfig cfg;
        const auto &v = it.value();
        const char *initialKeys[] = {"initial", "init", "parameters_initial"};
        for (const char *key : initialKeys) {
            if (v.contains(key) && v[key].is_array()) {
                cfg.initial = v[key].get<std::vector<double>>();
                break;
            }
        }
        const char *limitKeys[] = {"limits", "ranges", "parameter_limits"};
        for (const char *key : limitKeys) {
            if (!v.contains(key) || !v[key].is_array()) continue;
            for (const auto &row : v[key]) {
                if (!row.is_array() || row.size() < 2) continue;
                if (!row[0].is_number() || !row[1].is_number()) continue;
                cfg.limits.emplace_back(row[0].get<double>(), row[1].get<double>());
            }
            break;
        }
        const char *fixedKeys[] = {"fixed", "fix", "fix_parameters", "fixed_parameters"};
        for (const char *key : fixedKeys) {
            if (!v.contains(key) || !v[key].is_array()) continue;
            for (const auto &entry : v[key]) {
                if (entry.is_boolean()) {
                    cfg.fixed.push_back(entry.get<bool>());
                } else if (entry.is_number()) {
                    cfg.fixed.push_back(entry.get<double>() != 0.0);
                } else {
                    cfg.fixed.push_back(false);
                }
            }
            break;
        }
        if (!cfg.initial.empty() || !cfg.limits.empty() || !cfg.fixed.empty()) out[it.key()] = std::move(cfg);
    }
    return out;
}

std::map<std::string, std::map<std::string, SpectrumFunctionConfig>>
ParseSpectrumFitParameterConfigsByCentrality(const GeneralHelper::Json &j) {
    std::map<std::string, std::map<std::string, SpectrumFunctionConfig>> out;
    if (!j.is_object()) return out;
    for (auto it = j.begin(); it != j.end(); ++it) {
        if (!it.value().is_object()) continue;
        auto parsed = ParseSpectrumFitParameterConfigs(it.value());
        if (!parsed.empty()) out[it.key()] = std::move(parsed);
    }
    return out;
}

std::map<std::string, bool> ParseCentralityBoolMap(const GeneralHelper::Json &j) {
    std::map<std::string, bool> out;
    if (!j.is_object()) return out;
    for (auto it = j.begin(); it != j.end(); ++it) {
        const auto &v = it.value();
        if (v.is_boolean()) {
            out[it.key()] = v.get<bool>();
        } else if (v.is_number()) {
            out[it.key()] = v.get<double>() != 0.0;
        }
    }
    return out;
}

std::map<std::string, std::vector<std::string>> ParseCentralityStringVectorMap(const GeneralHelper::Json &j) {
    std::map<std::string, std::vector<std::string>> out;
    if (!j.is_object()) return out;
    for (auto it = j.begin(); it != j.end(); ++it) {
        if (!it.value().is_array()) continue;
        out[it.key()] = it.value().get<std::vector<std::string>>();
    }
    return out;
}

std::map<std::string, std::string> ParseCentralityStringMap(const GeneralHelper::Json &j) {
    std::map<std::string, std::string> out;
    if (!j.is_object()) return out;
    for (auto it = j.begin(); it != j.end(); ++it) {
        if (!it.value().is_string()) continue;
        out[it.key()] = it.value().get<std::string>();
    }
    return out;
}


} // namespace
} // namespace UnifiedAnalysis
