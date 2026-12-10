#pragma once

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <nlohmann/json.hpp>

namespace GeneralHelper {

using Json = nlohmann::json;

inline Json LoadJsonFile(const std::string &path) {
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Cannot open JSON file: " + path);
    }
    Json j;
    ifs >> j;
    return j;
}

inline void SaveJsonFile(const std::string &path, const Json &j, int indent = 2) {
    std::filesystem::path p(path);
    if (p.has_parent_path()) {
        std::error_code ec;
        std::filesystem::create_directories(p.parent_path(), ec);
    }
    std::ofstream ofs(path);
    if (!ofs.is_open()) {
        throw std::runtime_error("Cannot write JSON file: " + path);
    }
    ofs << j.dump(indent) << "\n";
}

inline void MergeJson(Json &base, const Json &override) {
    if (!override.is_object()) {
        base = override;
        return;
    }
    if (!base.is_object()) {
        base = Json::object();
    }
    for (auto it = override.begin(); it != override.end(); ++it) {
        const auto &key = it.key();
        const auto &val = it.value();
        if (base.contains(key) && base[key].is_object() && val.is_object()) {
            MergeJson(base[key], val);
        } else {
            base[key] = val;
        }
    }
}

} // namespace GeneralHelper
