#include <h3l/working_point/WorkingPoint.h>

#include <h3l/core/GeneralHelper.h>
#include <h3l/corrections/Acceptance.h>

using namespace GeneralHelper;
using namespace AcceptanceHelper;

void read_score_eff_file(const std::string &path, std::vector<double> &scores, std::vector<double> &effs){
  scores.clear(); effs.clear();
  std::ifstream ifs(path);
  if(!ifs){ return; }
  std::string line;
  while(std::getline(ifs, line)){
    if(line.empty() || line[0]=='#') continue;
    std::stringstream ss(line);
    double s,e; ss >> s >> e; if(ss.fail()) continue;
    scores.push_back(s); effs.push_back(e);
  }
}

struct SpectrumFunctionMatch {
  TF1 *func = nullptr;
  std::string name;
  double cenMin = 0.0;
  double cenMax = 0.0;
  bool exact = false;
};

static bool ParseBlastWaveCentralityName(const std::string &name, double &cenMin, double &cenMax) {
  const std::string prefix = "BlastWave_";
  if (name.rfind(prefix, 0) != 0) return false;
  const std::string rest = name.substr(prefix.size());
  const auto pos = rest.find('_');
  if (pos == std::string::npos) return false;
  try {
    cenMin = std::stod(rest.substr(0, pos));
    cenMax = std::stod(rest.substr(pos + 1));
  } catch (...) {
    return false;
  }
  return std::isfinite(cenMin) && std::isfinite(cenMax) && cenMax > cenMin;
}

static SpectrumFunctionMatch FindBestBlastWaveForCentrality(TFile *file,
                                                            double targetCenMin,
                                                            double targetCenMax) {
  SpectrumFunctionMatch match;
  if (!file || file->IsZombie()) return match;

  const std::string exactName = std::string("BlastWave_") + EdgeToToken(targetCenMin) + "_" + EdgeToToken(targetCenMax);
  if (auto *exact = dynamic_cast<TF1 *>(file->Get(exactName.c_str()))) {
    match.func = exact;
    match.name = exactName;
    match.cenMin = targetCenMin;
    match.cenMax = targetCenMax;
    match.exact = true;
    return match;
  }

  double bestLeft = -std::numeric_limits<double>::infinity();
  double bestWidth = std::numeric_limits<double>::infinity();
  double bestAbsDistance = std::numeric_limits<double>::infinity();
  SpectrumFunctionMatch fallbackNearest;

  TIter next(file->GetListOfKeys());
  while (auto *obj = next()) {
    auto *key = dynamic_cast<TKey *>(obj);
    if (!key) continue;
    const std::string name = key->GetName();
    double cenMin = 0.0;
    double cenMax = 0.0;
    if (!ParseBlastWaveCentralityName(name, cenMin, cenMax)) continue;

    auto *func = dynamic_cast<TF1 *>(file->Get(name.c_str()));
    if (!func) continue;

    const double width = cenMax - cenMin;
    const double absDistance = std::fabs(cenMin - targetCenMin);
    if (absDistance < bestAbsDistance ||
        (std::fabs(absDistance - bestAbsDistance) < 1e-6 && width < (fallbackNearest.cenMax - fallbackNearest.cenMin))) {
      bestAbsDistance = absDistance;
      fallbackNearest.func = func;
      fallbackNearest.name = name;
      fallbackNearest.cenMin = cenMin;
      fallbackNearest.cenMax = cenMax;
      fallbackNearest.exact = false;
    }

    if (cenMin - targetCenMin > 1e-6) continue;
    if (cenMin > bestLeft + 1e-6 ||
        (std::fabs(cenMin - bestLeft) < 1e-6 && width < bestWidth)) {
      bestLeft = cenMin;
      bestWidth = width;
      match.func = func;
      match.name = name;
      match.cenMin = cenMin;
      match.cenMax = cenMax;
      match.exact = false;
    }
  }

  if (!match.func) match = fallbackNearest;
  return match;
}

WpInputs::WpInputs(const WpConfiguration &options) {
  auto &tree_name_mc = options.tree_name_mc;
  auto &mix_mode = options.mix_mode;
  auto &cen_bins = options.cen_bins;
  auto &pt_bins_by_centrality = options.pt_bins_by_centrality;
  auto &n_events_hist = options.n_events_hist;
  auto &spectrum_file = options.spectrum_file;
  auto &mc_path = options.mc_path;
  auto &analysisresults_paths = options.analysisresults_paths;
  auto &mc_paths = options.mc_paths;
  auto &basic_selection_data = options.basic_selection_data;
  auto &use_spectrum_may_be_needed = options.use_spectrum_may_be_needed;
  if(mix_mode == "cen_pt"){
    if(!analysisresults_paths.empty()){
      for(const auto &apath : analysisresults_paths){
        std::unique_ptr<TFile> fTmp(TFile::Open(apath.c_str(), "READ"));
        TH1 *hTmp = nullptr;
        if(fTmp && !fTmp->IsZombie() && !n_events_hist.empty()){
          hTmp = dynamic_cast<TH1*>(fTmp->Get(n_events_hist.c_str()));
        }
        if(hTmp){
          hEventsList.push_back(hTmp);
          fAnalysisFiles.push_back(std::move(fTmp));
        } else {
          printf("[Warn] Cannot load n_events_hist: %s from %s\n", n_events_hist.c_str(), apath.c_str());
        }
      }
    }
    if(use_spectrum_may_be_needed && !spectrum_file.empty()){
      fSpectrum.reset(TFile::Open(spectrum_file.c_str(), "READ"));
      if(!fSpectrum || fSpectrum->IsZombie()){
        printf("[Warn] Cannot open spectrum_file: %s\n", spectrum_file.c_str());
      }
    }
    if(!mc_paths.empty()){
      TChain mcChain(tree_name_mc.c_str());
      std::vector<std::unique_ptr<TFile>> fMCFiles;
      for(const auto &mpath : mc_paths){
        std::unique_ptr<TFile> fMC(TFile::Open(mpath.c_str(), "READ"));
        if(fMC && !fMC->IsZombie()){
          fillChainFromAO2D(mcChain, fMC.get());
          fMCFiles.push_back(std::move(fMC));
        } else {
          printf("[Warn] Cannot open mc_path: %s\n", mpath.c_str());
        }
      }
      if(mcChain.GetEntries() > 0){
        ROOT::RDataFrame rdfMc(mcChain);
        auto readyMc = CorrectAndConvertRDF(rdfMc, false, true, false);
        auto resPtPerCent = ComputeAcceptanceFlexible(
            readyMc,
            std::vector<double>{},
            std::vector<double>{},
            std::vector<std::vector<double>>{},
            cen_bins,
            pt_bins_by_centrality,
            basic_selection_data);
        hMcEffPtPerCent = resPtPerCent.acc_pt_per_cent;
        if(hMcEffPtPerCent.empty()){
          hMcEffPtPerCent = resPtPerCent.acc_pt_per_cent_matter;
        }
        if(hMcEffPtPerCent.empty()){
          hMcEffPtPerCent = resPtPerCent.acc_pt_per_cent_antimatter;
        }
        // Split charges use the existing generated-species acceptance histograms.
        if (options.matterSuffix == "_matter") {
          hMcEffPtPerCent = resPtPerCent.acc_pt_per_cent_matter;
        } else if (options.matterSuffix == "_antimatter") {
          hMcEffPtPerCent = resPtPerCent.acc_pt_per_cent_antimatter;
        }
        if(hMcEffPtPerCent.empty()){
          printf("[Warn] MC efficiency histograms for cen_pt are empty from %zu mc_paths\n", mc_paths.size());
        }
      } else {
        printf("[Warn] No entries in MC chain from %zu mc_paths\n", mc_paths.size());
      }
    }
  }
}

double ExpectedWpSignal(const WpConfiguration &options, WpInputs &inputs,
                        const BinContext &ctx, bool use_spectrum_this_bin) {
  auto &mix_mode = options.mix_mode;
  auto &cen_bins = options.cen_bins;
  auto &pt_bins_by_centrality = options.pt_bins_by_centrality;
  auto &spectrum_file = options.spectrum_file;
  auto &fSpectrum = inputs.fSpectrum;
  auto &hEventsList = inputs.hEventsList;
  auto &hMcEffPtPerCent = inputs.hMcEffPtPerCent;
      double expected_signal_base = 0.0;
      if(use_spectrum_this_bin && mix_mode == "cen_pt" && ctx.hasCen && ctx.hasPt && fSpectrum && !fSpectrum->IsZombie() && !hEventsList.empty()){
        constexpr double kBranchingRatio = 0.25;
        constexpr double kDeltaY = 2.0;
        const double kMatterAntiFactor =
            (options.matterSuffix == "_matter" || options.matterSuffix == "_antimatter") ? 1.0 : 2.0;
        std::string bw_name = std::string("BlastWave_") + EdgeToToken(ctx.cenmin) + "_" + EdgeToToken(ctx.cenmax);
        SpectrumFunctionMatch bwMatch = FindBestBlastWaveForCentrality(fSpectrum.get(), ctx.cenmin, ctx.cenmax);
        TF1 *bwFunc = bwMatch.func;
        if(!bwFunc){
          printf("  [Warn] Missing BW function %s in %s\n", bw_name.c_str(), spectrum_file.c_str());
        } else {
          if(!bwMatch.exact){
            printf("  [Info] Missing %s, use nearest-left BW %s for expected signal\n",
                   bw_name.c_str(), bwMatch.name.c_str());
          }
          double nEv = 0.0;
          for(auto *hEvents : hEventsList){
            if(!hEvents) continue;
            int binMin = hEvents->GetXaxis()->FindBin(ctx.cenmin + 1e-6);
            int binMax = hEvents->GetXaxis()->FindBin(ctx.cenmax - 1e-6);
            nEv += hEvents->Integral(binMin, binMax);
          }
          double bwInt = bwFunc->Integral(ctx.ptmin, ctx.ptmax);
          double mcEff = 1.0;
          int cenIdx = -1;
          for(size_t ic=0; ic+1<cen_bins.size(); ++ic){
            if(std::fabs(cen_bins[ic]-ctx.cenmin)<1e-6 && std::fabs(cen_bins[ic+1]-ctx.cenmax)<1e-6){
              cenIdx = static_cast<int>(ic);
              break;
            }
          }
          if(cenIdx >= 0 && cenIdx < (int)hMcEffPtPerCent.size() && hMcEffPtPerCent[cenIdx]){
            const auto &ptEdges = (cenIdx < (int)pt_bins_by_centrality.size()) ? pt_bins_by_centrality[cenIdx] : std::vector<double>{};
            int ptIdx = -1;
            for(size_t ip=0; ip+1<ptEdges.size(); ++ip){
              if(std::fabs(ptEdges[ip]-ctx.ptmin)<1e-6 && std::fabs(ptEdges[ip+1]-ctx.ptmax)<1e-6){
                ptIdx = static_cast<int>(ip);
                break;
              }
            }
            if(ptIdx >= 0){
              int binEff = ptIdx + 1;
              double val = hMcEffPtPerCent[cenIdx]->GetBinContent(binEff);
              if(std::isfinite(val) && val > 0.0) mcEff = val;
            }
          }

          double extYield = bwInt * nEv * mcEff * kBranchingRatio * kDeltaY * kMatterAntiFactor;
          if(std::isfinite(extYield) && extYield > 0.0){
            expected_signal_base = extYield;
            printf("  [Info] expected_signal_base from BW %s: N_ev=%.0f, Int(BW)=%.6g, eff=%.6g, BR=%.2f, dy=%.1f, M+A=%.1f, S=%.6g\n",
                   bwMatch.name.c_str(), nEv, bwInt, mcEff, kBranchingRatio, kDeltaY, kMatterAntiFactor, extYield);
          } else {
            printf("  [Warn] Non-positive BW expected yield\n");
          }
        }
      } else if(mix_mode == "cen_pt" && ctx.hasCen && ctx.hasPt && !use_spectrum_this_bin) {
        printf("  [Info] use_spectrum=false: expected signal counts will use pol0 fit to S(3#sigma)/eff.\n");
      }

      return expected_signal_base;
}

WpScoreEvents ReadWpScoreEvents(ROOT::RDataFrame &df) {
      const auto nSlots = df.GetNSlots();
      std::vector<std::vector<std::pair<float,double>>> slotPairs(nSlots);
      df.ForeachSlot([&](unsigned int slot, double mass, float score){
        slotPairs[slot].emplace_back(score, mass);
      }, {"fMassH3L", "model_output"});

      std::vector<std::pair<float,double>> events;
      size_t totalEv = 0; for (const auto &v : slotPairs) totalEv += v.size();
      events.reserve(totalEv);
      for (auto &v : slotPairs) {
        events.insert(events.end(), v.begin(), v.end());
      }
      std::sort(events.begin(), events.end(), [](const auto &a, const auto &b){ return a.first > b.first; });
      return events;
}
