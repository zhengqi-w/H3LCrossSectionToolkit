#pragma once

#include "Dependencies.h"
#include "RunState.h"
#include "Groups.h"

namespace UnifiedAnalysis { namespace {

void WriteAdditionalDaughterDistributionSummary(const SpectrumRunContext &context, SpectrumRunState &state) {
    if (context.captureOnly || state.daughterDistributionGroups.empty()) return;
    const auto &run = context.runCfg;
    auto &file = context.fout;
    auto groups = state.daughterDistributionGroups;
    std::stable_sort(groups.begin(), groups.end(), [](const MotherBinOverviewEntry &a, const MotherBinOverviewEntry &b) {
        return a.lowerBound < b.lowerBound;
    });
    std::vector<MotherBinDaughterDistribution> distributions;
    for (const auto &group : groups) {
        auto *histogram = dynamic_cast<TH1D *>(file.Get((group.directory + "/std/h_corrected_counts").c_str()));
        auto *fit = dynamic_cast<TF1 *>(file.Get((group.directory + "/std/f_exp_" + SanitizeName(group.directory)).c_str()));
        if (!histogram) throw std::runtime_error("Daughter overview missing corrected distribution for " + group.directory);
        distributions.push_back({group.label, histogram, fit});
    }
    TDirectory *summary = file.GetDirectory("summary");
    if (!summary) summary = file.mkdir("summary");
    TDirectory *directory = summary->GetDirectory("daughter_distribution_overviews");
    if (!directory) directory = summary->mkdir("daughter_distribution_overviews");
    if (!directory) throw std::runtime_error("Cannot create daughter distribution overview output directory");
    TDirectory::TContext output(directory);
    auto overview = MakeMergedDaughterDistributionCanvas("c_merged_ct_distributions_" + context.modeName,
        distributions, "#it{c}t (cm)", "d#it{N}_{corr}/d(#it{c}t) (cm^{-1})", run.isMatter, run.plotLabels);
    if (overview) overview->Write(overview->GetName(), TObject::kOverwrite);
}

void WriteAdditionalSpectrumSummaries(const SpectrumRunContext &context, SpectrumRunState &state) {
    WriteAdditionalDaughterDistributionSummary(context, state);
    if (!context.isSpectrumMode || context.captureOnly) return;
    const auto &run = context.runCfg;
    auto &file = context.fout;
    std::vector<MergedCentralitySpectrum> spectra;
    for (size_t i = 0; i + 1 < run.cenBins.size(); ++i) {
        const std::string group = BuildRangeLabel("cen", run.cenBins[i], run.cenBins[i + 1]);
        auto *stat = dynamic_cast<TH1D *>(file.Get((group + "/h_final_spectrum_stat").c_str()));
        auto *systematic = dynamic_cast<TGraphAsymmErrors *>(file.Get((group + "/g_final_spectrum_sys").c_str()));
        auto *fit = dynamic_cast<TF1 *>(file.Get((group + "/std/f_bgbw_" + group).c_str()));
        if (!stat || !fit) {
            throw std::runtime_error("Spectrum summary missing corrected spectrum or BGBW fit for " + group);
        }
        spectra.push_back({run.cenBins[i], run.cenBins[i + 1], stat, systematic, fit});
    }
    TDirectory *summary = file.GetDirectory("summary");
    if (!summary) summary = file.mkdir("summary");
    TDirectory *directory = summary->GetDirectory("spectrum_overviews");
    if (!directory) directory = summary->mkdir("spectrum_overviews");
    if (!directory) throw std::runtime_error("Cannot create spectrum overview output directory");
    TDirectory::TContext output(directory);
    auto merged = MakeMergedCentralitySpectrumCanvas("c_merged_centrality_spectra", spectra, run.isMatter, run.plotLabels);
    if (merged) merged->Write(merged->GetName(), TObject::kOverwrite);
    const auto csvPath = (std::filesystem::path(run.outputRoot).parent_path() / "mean_pt_vs_multiplicity.csv").string();
    if (run.relatedMultiplicityCenter.size() + 1 == run.cenBins.size()) {
        auto mean = MakeMeanPtMultiplicityCanvas("c_mean_pt_vs_multiplicity", state.meanPtSummaryRows,
            run.cenBins, run.relatedMultiplicityCenter, run.relatedMultiplicityUncertainty, run.plotLabels, csvPath, directory);
        if (mean) mean->Write(mean->GetName(), TObject::kOverwrite);
    } else {
        Warning("MeanPtSummary", "Multiplicity coverage unavailable; mean-pT versus multiplicity canvas not produced");
    }
}

} } // namespace UnifiedAnalysis
