#pragma once

#include <TCanvas.h>
#include <TDecompChol.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TMath.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TBox.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TRandom3.h>
#include <TVectorD.h>

#include <ROOT/RDataFrame.hxx>

#include "third_party/alipwg/AliPWGFunc.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace UnifiedAnalysis {

using SpectrumParLimit = std::pair<double, double>;

struct SpectrumFunctionConfig {
    std::vector<double> initial;
    std::vector<SpectrumParLimit> limits;
    std::vector<bool> fixed;
};

struct IntegralYieldConfig {
    std::string nominalFitFunc{"fBGBW"};
    std::map<std::string, std::string> nominalFitFuncByCentrality;
    std::vector<std::string> fitFuncCandidates;
    std::map<std::string, std::vector<std::string>> fitFuncCandidatesByCentrality;
    std::map<std::string, SpectrumFunctionConfig> fitFuncParameters;
    std::map<std::string, std::map<std::string, SpectrumFunctionConfig>> fitFuncParametersByCentrality;
    std::map<std::string, bool> fitFixByCentrality;
    bool doSystematics{true};
    int nTrailsForIntegralSyst{1000};
    int nCombinationsForExtrapolation{500};
    double branchingRatioFractionalUncertainty{0.08};
    double integrateMin{0.0};
    double integrateMax{10.0};
    bool rejectFitFuncByChi2{false};
    double fitFuncMaxChi2Ndf{5.0};
    double fitFuncFallbackFraction{0.20};
    double gaussFitMaxChi2Ndf{3.0};
    double extrapToyMaxChi2Ndf{-1.0};
    double statFitCovMaxFraction{0.20};
    double fitRangeMin{0.0};
    double fitRangeMax{10.0};
    double lowPtMaxFactor{10.0};
    bool useMinosErrors{false};
    double absorptionLength{0.5};
    bool usePerformanceLabel{false};
    std::string performanceLabel;
    std::string collisionSystem;
    std::string collisionEnergy;
    std::string period;
    std::string periodMark;
    std::string isMatter;
};

struct IntegralYieldInput {
    std::string groupTag;
    double cenMin{0.0};
    double cenMax{0.0};
    TH1D *hCorrected{nullptr};
    TH1D *hCorrectedSyst{nullptr};
    std::vector<TH1D*> absorptionVariants;
    std::vector<std::string> absorptionVariantLabels;
    std::vector<std::vector<double>> trailCorrectedValuesByBin;
    std::vector<std::vector<double>> trailCorrectedValuesByTrialBin;
    std::vector<double> measuredPtEdges;
};

struct IntegralFitParameterRow {
    std::string functionName;
    std::string parameterName;
    int parameterIndex{-1};
    double value{0.0};
    double error{0.0};
    double limitMin{0.0};
    double limitMax{0.0};
    bool hasLimits{false};
    bool isFixed{false};
    double chi2{0.0};
    int ndf{0};
    double chi2Ndf{0.0};
    bool isNominal{false};
    bool rejectedByChi2{false};
    bool rejectedByLowPt{false};
};

struct IntegralYieldResult {
    bool ok{false};
    double cenMin{0.0};
    double cenMax{0.0};
    double value{0.0};
    double statErr{0.0};

    double systExtrapolation{0.0};
    double systFitFunction{0.0};
    double systAbsorption{0.0};
    double systTrails{0.0};
    double systBranchingRatio{0.0};
    double systTotal{0.0};

    std::unique_ptr<TF1> fNominal;
    std::vector<std::unique_ptr<TF1>> fFitCandidates;
    std::vector<IntegralFitParameterRow> fitParameterRows;

    std::unique_ptr<TH1D> hExtrapRatioDist;
    std::unique_ptr<TH1D> hIntegralTrailDist;
    std::unique_ptr<TH1D> hAbsorptionYieldScan;
    std::unique_ptr<TH1D> hSystSources;
    std::unique_ptr<TH1D> hSystSourceFractions;
    std::unique_ptr<TH1D> hIntegralYieldOneBin;

    std::unique_ptr<TCanvas> cNominalAndFunctions;
    std::unique_ptr<TCanvas> cFitFunctionParameters;
    std::unique_ptr<TCanvas> cExtrapolation;
    std::unique_ptr<TCanvas> cAbsorptionYieldScan;
    std::unique_ptr<TCanvas> cTrails;
    std::unique_ptr<TCanvas> cSources;
    std::unique_ptr<TCanvas> cIntegralYieldOneBin;
};

}
