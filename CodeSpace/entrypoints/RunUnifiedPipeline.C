// ROOT launcher adapter. Policy and provenance live in the ROOT-free CLI.
#include <TSystem.h>

#include <filesystem>
#include <iostream>
#include <string>

namespace H3LLegacyLauncher {
std::string ShellQuote(const std::string &value) {
    std::string out = "'";
    for (char c : value) out += c == '\'' ? "'\\''" : std::string(1, c);
    return out + "'";
}
}

int RunUnifiedPipeline(const char *configPath = "",
                       const char *stage = "analysis", bool dryRun = false) {
    if (!configPath || !*configPath) {
        std::cerr << "[RunUnifiedPipeline] Provide an explicit configs/runs/*.yaml file." << std::endl;
        gSystem->Exit(2);
        return 2;
    }
    const char *pythonEnv = gSystem->Getenv("PYTHON_EXECUTABLE");
    const char *rootEnv = gSystem->Getenv("H3L_TOOLKIT_ROOT");
    const std::string python = pythonEnv ? pythonEnv : "python3";
    const std::filesystem::path root = rootEnv ? std::filesystem::path(rootEnv)
        : std::filesystem::absolute(__FILE__).parent_path().parent_path();
    const std::string command = H3LLegacyLauncher::ShellQuote(python) + " " +
        H3LLegacyLauncher::ShellQuote((root / "scripts/runtime/h3l.py").string()) + " run " +
        H3LLegacyLauncher::ShellQuote(configPath ? configPath : "") + " --stage " +
        H3LLegacyLauncher::ShellQuote(stage ? stage : "analysis") + (dryRun ? " --dry-run" : "");
    const int code = gSystem->Exec(command.c_str());
    if (code != 0) {
        std::cerr << "[RunUnifiedPipeline] Launcher failed: " << code << std::endl;
        gSystem->Exit(code > 0 && code < 126 ? code : 1);
    }
    return code;
}
