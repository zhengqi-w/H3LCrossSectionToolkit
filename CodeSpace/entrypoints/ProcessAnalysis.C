// Interpreted ROOT adapter. Production logic lives in the domain library.
#include <TCanvas.h>
#include <TSystem.h>

R__LOAD_LIBRARY(libHist)
R__LOAD_LIBRARY(libGraf)
R__LOAD_LIBRARY(libGpad)

#include "../third_party/alipwg/AliPWGFunc.cxx"
#include "../src/cpp/analysis/AnalysisEngine.cxx"
#include "../src/cpp/binning/BinPlanBuilder.cxx"
#include "../src/cpp/integrated_yield/IntegratedYield.cxx"
#include "../src/cpp/analysis/WorkflowRunner.cxx"

#include <exception>
#include <iostream>
#include <string>

int ProcessAnalysis(const char *configPath = "",
                    const char *modeOverride = "") {
    if (!configPath || std::string(configPath).empty()) {
        std::cerr << "[ProcessAnalysis] config path is empty" << std::endl;
        return 1;
    }
    try {
        UnifiedAnalysis::AnalysisEngine engine;
        return engine.Run(configPath, modeOverride ? std::string(modeOverride) : std::string());
    } catch (const std::exception &ex) {
        std::cerr << "[ProcessAnalysis] Error: " << ex.what() << std::endl;
        return 1;
    }
}
