#ifndef H3L_WORKING_POINT_WORKING_POINT_H
#define H3L_WORKING_POINT_WORKING_POINT_H

#include <h3l/working_point/Configuration.h>
#include <TFile.h>
#include <TTree.h>
#include <TChain.h>
#include <TSystem.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TString.h>
#include <Rtypes.h>
#include <TDirectory.h>
#include <TMath.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TPaveText.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TKey.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <memory>
#include <algorithm>
#include <unordered_map>
#include <cctype>
#include <cmath>
#include <limits>
#include <filesystem>
#include <stdexcept>

#include <nlohmann/json.hpp>

#include <RooRealVar.h>
#include <RooDataHist.h>
#include <RooArgList.h>
#include <RooChebychev.h>
#include <RooAddPdf.h>
#include <RooFit.h>
#include <RooAbsReal.h>
#include <RooCrystalBall.h>
#include <RooPlot.h>
#include <RooMsgService.h>

#include <ROOT/RDataFrame.hxx>
#include <RooArgSet.h>
#include <RooDataSet.h>
#include <RooFitResult.h>
#include <TF1.h>
#include <TH1D.h>
#include <TH1F.h>

struct BinContext {
  bool hasCen{false};
  bool hasPt{true};
  bool hasRad{false};
  bool hasCt{true};
  double cenmin{0}, cenmax{0};
  double ptmin{0}, ptmax{0};
  double radmin{0}, radmax{0};
  double ctmin{0}, ctmax{0};
  int mode{0}; // optional log code
  std::string label;
  std::string desc;
};

struct WpInputs {
  std::vector<std::unique_ptr<TFile>> fAnalysisFiles;
  std::unique_ptr<TFile> fSpectrum;
  std::vector<TH1*> hEventsList;
  std::vector<TH1D*> hMcEffPtPerCent;

  explicit WpInputs(const WpConfiguration &options);
};

enum class WPFormat { Full, CenPt, PtCt, RadCt, PtOnly, CtOnly };

struct WpSummary {
  std::string wp_txt;
  std::vector<std::string> wp_lines;
  WPFormat wp_format;

  explicit WpSummary(const WpConfiguration &options);
  WPFormat format_from_mix(const std::string &mode);
  std::string header_for_format(WPFormat fmt);
  WPFormat detect_format_from_lines(WPFormat current);
  std::string make_key_string(double cenmin, double cenmax, double ptmin, double ptmax,
                                    double radmin, double radmax, double ctmin, double ctmax);
  std::string parse_line_key(const std::string &line);
  void upsert_wp_line(bool hasCen, bool hasPt, bool hasRad, bool hasCt,
                               double cenmin, double cenmax, double ptmin, double ptmax,
                               double radmin, double radmax, double ctmin, double ctmax,
                               double bestScore, double bestEff, double bestSig);
  void Write();
};

struct WpMassModel {
  double mmin;
  double mmax;
  RooRealVar m_global;
  double init_mean = 2.991;
  double init_sigma = 1.7e-3;
  double tail_alphaL = 1.5;
  double tail_nL = 2.0;
  double tail_alphaR = 1.5;
  double tail_nR = 2.0;
  nlohmann::json mc_diagnostics;

  explicit WpMassModel(const WpConfiguration &options);
};

struct WpScanResult {
  std::vector<double> sig_vals;
  std::vector<double> sig_vals_2sigma;
  std::vector<double> sig_vals_4sigma;
  std::vector<double> chi2_ndf_vals;
  std::vector<double> sideband_diff_vals;
  std::vector<double> s3_over_eff_vals;
  std::vector<double> s3_over_eff_vals_err;
  std::vector<double> S3_vals;
  std::vector<double> B3_vals;
  std::vector<double> B2_vals;
  std::vector<double> B4_vals;
  std::vector<double> mean_vals;
  std::vector<double> sigma_vals;
  std::vector<double> mean_err_vals;
  std::vector<double> sigma_err_vals;
  std::vector<bool> valid;
  std::vector<nlohmann::json> fit_diagnostics;
  std::vector<std::shared_ptr<RooPlot>> valid_frames;
  std::vector<std::shared_ptr<RooFitResult>> fit_results;

  explicit WpScanResult(const std::vector<double> &scores);
};

// Keep the incremental ROOT objects alive through QA and output-file closure.
struct WpScoreSample {
  RooArgSet global_vars;
  RooDataSet dataSetIncremental;
  TH1D hCum;

  WpScoreSample(WpMassModel &model, int mass_nbins);
};

struct WpBestPoint {
  double bestScore;
  double bestEff;
  double bestSig;
};

using WpScoreEvents = std::vector<std::pair<float, double>>;

void read_score_eff_file(const std::string &path, std::vector<double> &scores,
                         std::vector<double> &effs);
bool UseWpSpectrumForContext(const WpConfiguration &options, const BinContext &ctx);
double ExpectedWpSignal(const WpConfiguration &options, WpInputs &inputs,
                        const BinContext &ctx, bool use_spectrum_this_bin);
WpScoreEvents ReadWpScoreEvents(ROOT::RDataFrame &df);
void FitWpMcSignal(const WpConfiguration &options, WpMassModel &model,
                   bool has_mc_snapshot, const std::string &snap_path_mc,
                   const std::string &label, TFile &fout, TDirectory *dFits);
void FitWpScoreScan(const WpConfiguration &options, WpMassModel &model,
                    WpScoreSample &sample, WpScanResult &scan,
                    const WpScoreEvents &events, const std::vector<double> &scores,
                    const std::vector<double> &effs, const std::string &label,
                    bool use_spectrum_this_bin, double expected_signal_base,
                    TDirectory *dFits);
void MakeBestWpFitFrame(const WpConfiguration &options, WpMassModel &model,
                        const WpScoreEvents &events, TDirectory *dFits,
                        const std::string &outputLabel,
                        double scoreForFit, double effForFit, double sigForFit,
                        const WpScanResult &scan, int selectedOriginalIndex);
WpBestPoint ScanAndWriteWpQA(const WpConfiguration &options, const BinContext &ctx,
                            WpMassModel &model, WpScanResult &scan,
                            const WpScoreEvents &events,
                            const std::vector<double> &scores, const std::vector<double> &effs,
                            bool use_spectrum_this_bin, double expected_signal_base,
                            TFile &fout, TDirectory *dFits, TDirectory *dSigs,
                            const std::string &outputLabel);
int ProcessWpBin(const WpConfiguration &options, WpInputs &inputs,
                 WpSummary &summary, const BinContext &ctx);
int ProcessWpContext(const WpConfiguration &options, WpInputs &inputs,
                     WpSummary &summary, const BinContext &ctx);
bool RunWpBins(const WpConfiguration &options, WpInputs &inputs, WpSummary &summary);
static int ProcessWPImpl(const char *config_path, const char *mix_mode_override);

#endif
