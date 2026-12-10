#pragma once

#include "h3l/corrections/CorrectionTypes.h"

namespace UnifiedAnalysis {

inline std::unique_ptr<TChain> MakeChainFromFileForCorrection(const std::string &file, const std::string &tree) {
    auto chain = std::make_unique<TChain>(tree.c_str());
    TFile f(file.c_str(), "READ");
    if (f.IsZombie()) {
        throw std::runtime_error("Failed to open " + file);
    }
    TTree *t = dynamic_cast<TTree *>(f.Get(tree.c_str()));
    if (t) {
        chain->Add(file.c_str());
    } else {
        GeneralHelper::fillChainFromAO2D(*chain, &f);
    }
    if (chain->GetEntries() == 0) {
        throw std::runtime_error("No entries found for tree " + tree + " in " + file);
    }
    return chain;
}

inline int FindPtIndex(const std::vector<double> &ptBins, double ptMin, double ptMax) {
    for (size_t ipt = 0; ipt + 1 < ptBins.size(); ++ipt) {
        if (std::abs(ptBins[ipt] - ptMin) < 1e-6 && std::abs(ptBins[ipt + 1] - ptMax) < 1e-6) {
            return static_cast<int>(ipt);
        }
    }
    return -1;
}

inline bool SameBinEdges(const std::vector<double> &lhs,
                         const std::vector<double> &rhs,
                         double tolerance = 1e-6) {
    if (lhs.size() != rhs.size()) return false;
    for (size_t i = 0; i < lhs.size(); ++i) {
        if (std::abs(lhs[i] - rhs[i]) >= tolerance) return false;
    }
    return true;
}

inline int FindCentralityIndex(const std::vector<double> &cenBins, double cenMin, double cenMax) {
    for (size_t ic = 0; ic + 1 < cenBins.size(); ++ic) {
        if (std::abs(cenBins[ic] - cenMin) < 1e-6 && std::abs(cenBins[ic + 1] - cenMax) < 1e-6) {
            return static_cast<int>(ic);
        }
    }
    return -1;
}

inline int FindPtIndexInPerCentBinning(const std::vector<std::vector<double>> &ptBinsByCentrality,
                                       int cenIdx,
                                       double ptMin,
                                       double ptMax) {
    if (cenIdx < 0 || static_cast<size_t>(cenIdx) >= ptBinsByCentrality.size()) return -1;
    return FindPtIndex(ptBinsByCentrality[static_cast<size_t>(cenIdx)], ptMin, ptMax);
}

inline const BinningCorrectionConfig::SpectrumMcCentralityOverride*
FindSpectrumMcCentralityOverride(const BinningCorrectionConfig &cfg, double cenMin, double cenMax) {
    if (!cfg.useSpectrumMcCentralityOverrides) return nullptr;
    for (const auto &ov : cfg.spectrumMcCentralityOverrides) {
        if (std::abs(ov.targetMin - cenMin) < 1e-6 &&
            std::abs(ov.targetMax - cenMax) < 1e-6 &&
            ov.sourceMax > ov.sourceMin) {
            return &ov;
        }
    }
    return nullptr;
}

inline ROOT::RDF::RNode ApplyCalibratedItsNsigmaForAcceptance(ROOT::RDF::RNode node,
                                                             const BinningCorrectionConfig &cfg) {
    if (!cfg.useCalibratedItsNsigma) return node;
    if (cfg.calibratedItsMcSignalParameters.size() != 3 || cfg.calibratedItsMcRelativeResolution <= 0.0) {
        throw std::runtime_error("use_calibrated_its_nsigma is enabled, but calibrated_its_nsigma.mc is invalid.");
    }
    const double p0 = cfg.calibratedItsMcSignalParameters[0];
    const double p1 = cfg.calibratedItsMcSignalParameters[1];
    const double p2 = cfg.calibratedItsMcSignalParameters[2];
    const double res = cfg.calibratedItsMcRelativeResolution;
    const std::string bg = Form("(TMath::Abs(fPHe3)/%.12g)", Physics::He3PID::mass_helion_GeV);
    const std::string expected = Form("((%.16g/TMath::Power(%s,%.16g))+%.16g)", p0, bg.c_str(), p1, p2);
    const std::string expr = Form("static_cast<float>(((fAvgClSizeCosLambda-(%s))/(%.16g*(%s))))",
                                  expected.c_str(), res, expected.c_str());
    auto out = node.Redefine("fNSigmaITSHe3", expr);
    return out.Redefine("fNSigmaITSHe", "fNSigmaITSHe3");
}

}
