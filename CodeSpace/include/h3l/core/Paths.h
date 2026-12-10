#ifndef H3L_PORTABLE_PATHS_H
#define H3L_PORTABLE_PATHS_H

#include <cstdlib>
#include <filesystem>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>

namespace H3LPaths {

inline std::string Root(const std::string &name) {
    if (const char *value = std::getenv(name.c_str())) {
        if (*value) return value;
    }
    const auto sourceRoot = std::filesystem::path(__FILE__).parent_path()
                                .parent_path().parent_path().parent_path();
    if (name == "H3L_TOOLKIT_ROOT") return sourceRoot.string();
    if (name == "H3L_WORK_ROOT") return (sourceRoot / "work").string();
    if (name == "H3L_RESOURCE_ROOT") return (sourceRoot / "resources").string();
    throw std::runtime_error("Unset path variable: " + name);
}

inline std::string Expand(std::string value) {
    std::size_t offset = 0;
    while ((offset = value.find("${", offset)) != std::string::npos) {
        const auto end = value.find('}', offset + 2);
        if (end == std::string::npos) throw std::runtime_error("Invalid path placeholder: " + value);
        const auto replacement = Root(value.substr(offset + 2, end - offset - 2));
        value.replace(offset, end - offset + 1, replacement);
        offset += replacement.size();
    }
    return value;
}

// Stable storage also supports legacy const-char default function arguments.
inline const char *Path(const std::string &value) {
    static std::set<std::string> storage;
    static std::mutex mutex;
    const auto expanded = Expand(value);
    std::lock_guard<std::mutex> guard(mutex);
    return storage.insert(expanded).first->c_str();
}

} // namespace H3LPaths
#endif
