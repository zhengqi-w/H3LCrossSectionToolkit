#pragma once

#include <filesystem>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <thread>
#include <vector>
#include <cmath>
#include <memory>
#include <tuple>
#include <stdexcept>
#include <unordered_map>
#include <TRandom.h>
#include <ROOT/RDataFrame.hxx>
#include <algorithm>
#include <nlohmann/json.hpp>

#include "TCanvas.h"
#include "TStyle.h"
#include "TH1.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TColor.h"
#include "TROOT.h"
#include "TSystem.h"
// I/O / tree helpers
#include "TFile.h"
#include "TKey.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TF1.h"
#include "TChain.h"

#include <RooAbsPdf.h>
#include <RooAbsReal.h>
#include <RooAddPdf.h>
#include <RooArgList.h>
#include <RooArgSet.h>
#include <RooChebychev.h>
#include <RooCrystalBall.h>
#include <RooDataHist.h>
#include <RooDataSet.h>
#include <RooExponential.h>
#include <RooFit.h>
#include <RooFitResult.h>
#include <RooGaussian.h>
#include <RooPlot.h>
#include <RooRealVar.h>

#include "TPaveText.h"
#include "h3l/physics/Parameters.h"
