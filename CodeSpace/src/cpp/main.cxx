#include "h3l/analysis/AnalysisEngine.h"
#include <TROOT.h>

#include <exception>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << "Usage: h3l-analysis RESOLVED_CONFIG.json [MODE]\n"
                     "Use the h3l launcher to resolve paths and record a production run.\n";
        return 0;
    }
    if (argc < 2 || argc > 3) {
        std::cerr << "Usage: h3l-analysis RESOLVED_CONFIG.json [MODE]\n";
        return 2;
    }
    try {
        gROOT->SetBatch(true);
        UnifiedAnalysis::AnalysisEngine engine;
        return engine.Run(argv[1], argc == 3 ? argv[2] : "");
    } catch (const std::exception &error) {
        std::cerr << "[h3l-analysis] " << error.what() << '\n';
        return 1;
    }
}
