// ROOT does not propagate a macro's returned int to its process status. Keep
// the physics entry points unchanged and explicitly exit with that status.
#include <TROOT.h>
#include <TSystem.h>
#include <TFunction.h>
#include <TInterpreter.h>

#include <iostream>
#include <string>

namespace H3LRuntime {
std::string Quote(const std::string &value) {
    std::string out = "\"";
    for (char c : value) {
        if (c == '\\' || c == '"') out += '\\';
        out += c;
    }
    return out + "\"";
}
}

void H3LRunStage(const char *config, const char *stage, const char *mode) {
    const std::string selected(stage ? stage : "");
    const char *rootEnv = gSystem->Getenv("H3L_TOOLKIT_ROOT");
    const std::string root = rootEnv ? rootEnv : ".";
    gInterpreter->AddIncludePath((root + "/include").c_str());
    gInterpreter->AddIncludePath(root.c_str());
    std::string macro;
    std::string function;
    if (selected == "analysis") {
        macro = root + "/entrypoints/ProcessAnalysis.C";
        function = "ProcessAnalysis";
    } else if (selected == "wp") {
        macro = root + "/entrypoints/ProcessWP.C";
        function = "ProcessWP";
    } else {
        std::cerr << "[h3l] Invalid ROOT stage: " << selected << std::endl;
        gSystem->Exit(2);
        return;
    }
    if (gROOT->LoadMacro(macro.c_str()) < 0) {
        std::cerr << "[h3l] Could not load macro: " << macro << std::endl;
        gSystem->Exit(70);
        return;
    }
    auto *entry = gROOT->GetGlobalFunction(function.c_str());
    if (!entry || std::string(entry->GetReturnTypeName()) == "void") {
        std::cerr << "[h3l] Stage must expose an integer status: " << function << std::endl;
        gSystem->Exit(70);
        return;
    }
    Int_t error = TInterpreter::kNoError;
    const std::string call = function + "(" + H3LRuntime::Quote(config ? config : "") + "," +
                             H3LRuntime::Quote(mode ? mode : "") + ")";
    const Longptr_t code = gROOT->ProcessLine(call.c_str(), &error);
    gSystem->Exit(error == TInterpreter::kNoError ? (code == 0 ? 0 : (code > 0 && code < 126 ? code : 1)) : 70);
}
