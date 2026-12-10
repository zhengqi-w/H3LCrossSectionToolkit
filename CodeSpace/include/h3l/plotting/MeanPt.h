#pragma once

#include "h3l/fitting/SpectrumMoments.h"
#include "h3l/plotting/Labels.h"
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TDirectory.h>
#include <fstream>
#include <iomanip>

namespace UnifiedAnalysis {

struct MeanPtCentralityResult {
    double cenMin{0.0};
    double cenMax{0.0};
    SpectrumMeanPtResult moments;
};

inline std::unique_ptr<TCanvas> MakeMeanPtMultiplicityCanvas(
        const std::string &name, const std::vector<MeanPtCentralityResult> &results,
        const std::vector<double> &centralities, const std::vector<double> &multiplicities,
        const std::vector<double> &multiplicityErrors, const PlotLabelConfig &labels,
        const std::string &csvPath, TDirectory *destination) {
    if (centralities.size() != multiplicities.size() + 1)
        throw std::runtime_error("Mean pT summary: multiplicity and centrality coverage differ");
    if (!multiplicityErrors.empty() && multiplicityErrors.size() != multiplicities.size())
        throw std::runtime_error("Mean pT summary: multiplicity uncertainty coverage differs");
    for (size_t i = 0; i < multiplicities.size(); ++i) {
        const double x = multiplicities[i];
        const double ex = multiplicityErrors.empty() ? 0.0 : multiplicityErrors[i];
        if (!std::isfinite(x) || x <= 0.0 || !std::isfinite(ex) || ex < 0.0 ||
            !std::isfinite(x + ex) || x - ex <= 0.0)
            throw std::runtime_error("Mean pT summary: invalid multiplicity or uncertainty for log x axis at index " +
                                     std::to_string(i));
    }
    std::ofstream csv(csvPath);
    if (!csv) throw std::runtime_error("Cannot write mean pT summary: " + csvPath);
    csv << std::setprecision(12)
        << "centrality_min,centrality_max,multiplicity,multiplicity_err,pt_min,pt_max,mean_pt,fit_stat_err,valid,stat_valid,status,stat_status\n";
    auto *stat = new TGraphErrors();
    auto *noCovariance = new TGraphErrors();
    stat->SetName("g_mean_pt_vs_multiplicity_fit_stat");
    noCovariance->SetName("g_mean_pt_vs_multiplicity_no_covariance");
    double xmin = std::numeric_limits<double>::infinity(), xmax = -xmin;
    double ymin = xmin, ymax = xmax;
    std::vector<std::string> unavailable;
    for (size_t i = 0; i < multiplicities.size(); ++i) {
        const auto match = std::find_if(results.begin(), results.end(), [&](const MeanPtCentralityResult &r) {
            return std::abs(r.cenMin - centralities[i]) < 1e-6 && std::abs(r.cenMax - centralities[i + 1]) < 1e-6;
        });
        SpectrumMeanPtResult missing;
        const auto &m = match == results.end() ? missing : match->moments;
        const double ex = multiplicityErrors.empty() ? 0.0 : multiplicityErrors[i];
        csv << centralities[i] << ',' << centralities[i + 1] << ',' << multiplicities[i] << ',' << ex << ','
            << m.ptMin << ',' << m.ptMax << ',' << m.meanPt << ',' << m.statError << ','
            << m.valid << ',' << m.statValid << ',' << (match == results.end() ? "missing_bgbw_fit" : m.status)
            << ',' << (match == results.end() ? "unavailable" : m.statStatus) << '\n';
        if (!m.valid || !std::isfinite(m.meanPt)) {
            unavailable.push_back(std::to_string(static_cast<int>(centralities[i])) + "-" +
                                  std::to_string(static_cast<int>(centralities[i + 1])) + "%");
            continue;
        }
        TGraphErrors *graph = m.statValid ? stat : noCovariance;
        const int point = graph->GetN();
        graph->SetPoint(point, multiplicities[i], m.meanPt);
        graph->SetPointError(point, ex, m.statValid ? m.statError : 0.0);
        const double ey = m.statValid ? m.statError : 0.0;
        xmin = std::min(xmin, multiplicities[i] - ex); xmax = std::max(xmax, multiplicities[i] + ex);
        ymin = std::min(ymin, m.meanPt - ey); ymax = std::max(ymax, m.meanPt + ey);
    }
    auto out = std::make_unique<TCanvas>(name.c_str(), "Blast-Wave mean pT vs multiplicity", 950, 750);
    out->SetLeftMargin(0.14); out->SetRightMargin(0.05);
    out->SetBottomMargin(0.16); out->SetTopMargin(0.07); out->SetTicks(1, 1);
    out->SetLogx();
    const bool havePoints = stat->GetN() + noCovariance->GetN() > 0;
    if (!havePoints) { xmin = 1; xmax = 10; ymin = 0; ymax = 1; }
    const double logSpan = std::max(std::log(2.0), std::log(xmax) - std::log(xmin));
    const double frameXmin = xmin * std::exp(-0.06 * logSpan);
    const double frameXmax = xmax * std::exp(0.10 * logSpan);
    if (!std::isfinite(frameXmin) || !std::isfinite(frameXmax) ||
        frameXmin <= 0.0 || frameXmax <= frameXmin)
        throw std::runtime_error("Mean pT summary: invalid range for log x axis");
    const double dy = std::max(0.1, ymax - ymin);
    auto *frame = new TH2D((name + "_frame").c_str(),
        ";#LTd#it{N}_{ch}/d#eta#GT_{|#eta|<0.5};#LT#it{p}_{T}#GT_{BGBW} (GeV/#it{c})",
        100, frameXmin, frameXmax, 100,
        std::max(0.0, ymin - 0.22 * dy), ymax + 0.55 * dy);
    frame->SetDirectory(nullptr); frame->SetStats(false); frame->SetBit(TObject::kCanDelete);
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(0.043); frame->GetYaxis()->SetTitleSize(0.043);
    frame->GetXaxis()->SetTitleOffset(1.25); frame->GetYaxis()->SetTitleOffset(1.4);
    frame->GetXaxis()->SetLabelSize(0.035); frame->GetYaxis()->SetLabelSize(0.035);
    frame->Draw();
    stat->SetMarkerStyle(20); stat->SetMarkerColor(kBlue + 1); stat->SetLineColor(kBlue + 1);
    noCovariance->SetMarkerStyle(24); noCovariance->SetMarkerColor(kOrange + 7); noCovariance->SetLineColor(kOrange + 7);
    if (destination) {
        TDirectory::TContext directory(destination);
        stat->Write(stat->GetName(), TObject::kOverwrite);
        noCovariance->Write(noCovariance->GetName(), TObject::kOverwrite);
    }
    stat->SetBit(TObject::kCanDelete); noCovariance->SetBit(TObject::kCanDelete);
    stat->Draw("P SAME"); noCovariance->Draw("P SAME");
    TLatex text; text.SetNDC(); text.SetTextFont(42); text.SetTextSize(0.035);
    text.DrawLatex(0.18, 0.87, labels.usePerformance && !labels.performanceLabel.empty() ? labels.performanceLabel.c_str() : "ALICE");
    text.DrawLatex(0.18, 0.82, (labels.collisionSystem + ", " + labels.collisionEnergy).c_str());
    text.SetTextSize(0.027);
    text.DrawLatex(0.18, 0.77, "Fitted Blast-Wave moment; fit-statistical uncertainty only");
    if (!unavailable.empty()) {
        std::string note = "Unavailable BGBW mean:";
        for (const auto &label : unavailable) note += " " + label;
        text.SetTextColor(kRed + 1); text.DrawLatex(0.18, 0.72, note.c_str());
        Warning("MeanPtSummary", "%s (see CSV)", note.c_str());
    }
    if (noCovariance->GetN()) {
        TLegend legend(0.18, 0.16, 0.68, 0.26); legend.SetFillStyle(0); legend.SetBorderSize(0);
        if (stat->GetN()) legend.AddEntry(stat, "BW mean with fit covariance", "pe");
        legend.AddEntry(noCovariance, "BW mean; fit covariance unavailable", "p"); legend.DrawClone();
    }
    out->Modified(); out->Update();
    return out;
}

} // namespace UnifiedAnalysis
