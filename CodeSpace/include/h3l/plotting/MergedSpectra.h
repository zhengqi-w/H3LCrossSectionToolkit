#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/plotting/Labels.h"

#include <TColor.h>
#include <TStyle.h>

#include <algorithm>
#include <stdexcept>

namespace UnifiedAnalysis {

struct MergedCentralitySpectrum {
    double cenMin{0.0};
    double cenMax{0.0};
    TH1D *stat{nullptr};
    TGraphAsymmErrors *systematic{nullptr};
    TF1 *blastWave{nullptr};
};

// Match PaperPlots/DrawPtDifferentialYield.C without changing the global
// palette used by the other workflow plots.
inline std::vector<int> PaperCentralityColors(size_t count) {
    std::vector<int> previous;
    for (int i = 0; i < gStyle->GetNumberOfColors(); ++i)
        previous.push_back(TColor::GetColorPalette(i));
    gStyle->SetPalette(kRainBow);
    std::vector<int> colors;
    colors.reserve(count);
    for (size_t i = 0; i < count; ++i) {
        const double fraction = count <= 1 ? 0.0 : static_cast<double>(i) / (count - 1);
        colors.push_back(TColor::GetColorPalette(
            static_cast<int>((1.0 - fraction) * (gStyle->GetNumberOfColors() - 1))));
    }
    if (!previous.empty()) gStyle->SetPalette(static_cast<int>(previous.size()), previous.data());
    return colors;
}

inline std::string PaperSpectrumParticleLabel(const std::string &isMatter) {
    if (isMatter == "matter") return "{}^{3}_{#Lambda}H";
    if (isMatter == "antimatter") return "{}^{3}_{#bar{#Lambda}}#bar{H}";
    return "({}^{3}_{#Lambda}H + {}^{3}_{#bar{#Lambda}}#bar{H})/2";
}

// All display objects are independent pad-owned clones. The authoritative
// histograms, systematic graph and fitted TF1 remain unchanged. No fit or
// per-centrality multiplicative offset is applied by this plotting helper.
inline std::unique_ptr<TCanvas> MakeMergedCentralitySpectrumCanvas(
    const std::string &name,
    const std::vector<MergedCentralitySpectrum> &spectra,
    const std::string &isMatter = "both",
    const PlotLabelConfig &labels = PlotLabelConfig{}) {
    if (spectra.empty())
        throw std::runtime_error("Merged centrality spectrum requires at least one spectrum");

    double xMin = std::numeric_limits<double>::infinity();
    double xMax = -std::numeric_limits<double>::infinity();
    double yMin = std::numeric_limits<double>::infinity();
    double yMax = -std::numeric_limits<double>::infinity();
    for (const auto &item : spectra) {
        const std::string tag = std::to_string(item.cenMin) + "-" + std::to_string(item.cenMax);
        if (!item.stat || !item.blastWave || item.stat->GetNbinsX() < 1)
            throw std::runtime_error("Missing spectrum or nominal Blast-Wave for centrality " + tag);
        if (!(std::isfinite(item.cenMin) && std::isfinite(item.cenMax) && item.cenMax > item.cenMin))
            throw std::runtime_error("Invalid centrality interval in merged spectrum");
        for (int bin = 1; bin <= item.stat->GetNbinsX(); ++bin) {
            const double x = item.stat->GetBinCenter(bin);
            const double ex = 0.5 * item.stat->GetBinWidth(bin);
            const double y = item.stat->GetBinContent(bin);
            const double ey = item.stat->GetBinError(bin);
            if (!std::isfinite(y) || !std::isfinite(ey) || y <= 0.0 || ey < 0.0)
                throw std::runtime_error("Nonpositive/nonfinite merged spectrum bin in centrality " + tag +
                                         ", pT bin " + std::to_string(bin));
            xMin = std::min(xMin, x - ex);
            xMax = std::max(xMax, x + ex);
            yMin = std::min(yMin, std::max(1.e-30, y - ey));
            yMax = std::max(yMax, y + ey);
        }
        if (item.systematic) {
            if (item.systematic->GetN() != item.stat->GetNbinsX())
                throw std::runtime_error("Incomplete systematic graph in centrality " + tag);
            for (int point = 0; point < item.systematic->GetN(); ++point) {
                double x = 0.0, y = 0.0;
                item.systematic->GetPoint(point, x, y);
                const double exLow = item.systematic->GetErrorXlow(point);
                const double exHigh = item.systematic->GetErrorXhigh(point);
                const double eyLow = item.systematic->GetErrorYlow(point);
                const double eyHigh = item.systematic->GetErrorYhigh(point);
                if (!std::isfinite(x) || !std::isfinite(y) || y <= 0.0 ||
                    !std::isfinite(exLow) || !std::isfinite(exHigh) ||
                    !std::isfinite(eyLow) || !std::isfinite(eyHigh) ||
                    exLow < 0.0 || exHigh < 0.0 || eyLow < 0.0 || eyHigh < 0.0)
                    throw std::runtime_error("Invalid systematic point in centrality " + tag);
                xMin = std::min(xMin, x - exLow);
                xMax = std::max(xMax, x + exHigh);
                yMin = std::min(yMin, std::max(1.e-30, y - eyLow));
                yMax = std::max(yMax, y + eyHigh);
            }
        }
    }
    if (!(std::isfinite(xMin) && std::isfinite(xMax) && std::isfinite(yMin) &&
          std::isfinite(yMax) && xMin < xMax && yMin < yMax))
        throw std::runtime_error("Cannot determine merged spectrum drawing range");

    const auto colors = PaperCentralityColors(spectra.size());
    auto canvas = std::make_unique<TCanvas>(name.c_str(), "", 1200, 850);
    canvas->SetLogy();
    canvas->SetLeftMargin(0.14);
    canvas->SetRightMargin(0.26);
    canvas->SetTopMargin(0.05);
    canvas->SetBottomMargin(0.12);
    auto *frame = canvas->DrawFrame(xMin * 0.92, yMin * 0.35, xMax * 1.08, yMax * 8.0,
        ";#it{p}_{T} (GeV/#it{c});1/#it{N}_{ev} d^{2}#it{N}/d#it{y}d#it{p}_{T} [(GeV/#it{c})^{-1}]");
    frame->GetYaxis()->SetTitleOffset(1.55);

    std::vector<TH1D *> displayHistograms;
    std::vector<TF1 *> displayFits;
    displayHistograms.reserve(spectra.size());
    displayFits.reserve(spectra.size());
    const Style_t marker = isMatter == "matter" ? kFullCircle :
                           isMatter == "antimatter" ? kOpenSquare : kFullDiamond;
    // Curves are the underlay, as in the PaperDraft figure.
    for (size_t i = 0; i < spectra.size(); ++i) {
        const auto &item = spectra[i];
        auto *fit = static_cast<TF1 *>(item.blastWave->Clone((name + "_bw_" + std::to_string(i)).c_str()));
        fit->SetBit(TObject::kCanDelete);
        fit->SetLineColor(colors[i]);
        fit->SetLineStyle(2);
        fit->SetLineWidth(2);
        fit->SetNpx(500);
        fit->SetRange(item.stat->GetXaxis()->GetXmin(), item.stat->GetXaxis()->GetXmax());
        fit->Draw("SAME");
        displayFits.push_back(fit);
    }
    for (size_t i = 0; i < spectra.size(); ++i) {
        const auto *graph = spectra[i].systematic;
        if (!graph) continue;
        for (int point = 0; point < graph->GetN(); ++point) {
            double x = 0.0, y = 0.0;
            graph->GetPoint(point, x, y);
            auto *box = new TBox(x - graph->GetErrorXlow(point),
                std::max(1.e-30, y - graph->GetErrorYlow(point)),
                x + graph->GetErrorXhigh(point), y + graph->GetErrorYhigh(point));
            box->SetBit(TObject::kCanDelete);
            box->SetFillColorAlpha(colors[i], 0.20);
            box->SetLineColor(colors[i]);
            box->SetLineWidth(1);
            box->Draw("SAME");
        }
    }
    for (size_t i = 0; i < spectra.size(); ++i) {
        auto *histogram = static_cast<TH1D *>(spectra[i].stat->Clone((name + "_stat_" + std::to_string(i)).c_str()));
        histogram->SetDirectory(nullptr);
        histogram->SetBit(TObject::kCanDelete);
        histogram->SetStats(false);
        histogram->SetLineColor(colors[i]);
        histogram->SetMarkerColor(colors[i]);
        histogram->SetMarkerStyle(marker);
        histogram->SetMarkerSize(1.15);
        histogram->SetLineWidth(2);
        // TF1s attached to a histogram are not used by this overlay.
        histogram->GetListOfFunctions()->Clear();
        histogram->Draw("E SAME");
        displayHistograms.push_back(histogram);
    }

    TLatex text;
    text.SetNDC();
    text.SetTextAlign(31);
    text.SetTextFont(42);
    text.SetTextSize(0.026);
    text.DrawLatex(0.72, 0.92, "ALICE");
    text.SetTextSize(0.022);
    // The portable configuration's 5.36-TeV label historically omitted '='.
    // Use the exact PaperDraft typography for that collision energy.
    const std::string energy = labels.collisionEnergy.empty() || labels.collisionEnergy.find("5.36") != std::string::npos
        ? "#sqrt{#it{s}_{NN}} = 5.36 TeV" : labels.collisionEnergy;
    const std::string collision = (labels.collisionSystem.empty() ? "Pb--Pb" : labels.collisionSystem) +
        std::string(", ") + energy;
    text.DrawLatex(0.72, 0.878, collision.c_str());
    text.SetTextAlign(11);
    const std::string decay = isMatter == "antimatter" ?
        "{}^{3}_{#bar{#Lambda}}#bar{H} #rightarrow {}^{3}#bar{He} + #pi" :
        "{}^{3}_{#Lambda}H #rightarrow {}^{3}He + #pi";
    text.DrawLatex(0.76, 0.842, decay.c_str());

    auto *centralityLegend = new TLegend(0.76, 0.26, 0.98, 0.70);
    centralityLegend->SetBit(TObject::kCanDelete);
    centralityLegend->SetBorderSize(0);
    centralityLegend->SetFillStyle(0);
    centralityLegend->SetTextFont(42);
    centralityLegend->SetTextSize(0.028);
    for (size_t i = 0; i < spectra.size(); ++i) {
        std::ostringstream label;
        label << spectra[i].cenMin << "-" << spectra[i].cenMax << "%";
        centralityLegend->AddEntry(displayHistograms[i], label.str().c_str(), "p");
    }
    centralityLegend->Draw();
    auto *particleLegend = new TLegend(0.76, 0.72, 0.98, 0.82);
    particleLegend->SetBit(TObject::kCanDelete);
    particleLegend->SetBorderSize(0);
    particleLegend->SetFillStyle(0);
    particleLegend->SetTextFont(42);
    particleLegend->SetTextSize(0.028);
    particleLegend->AddEntry(displayHistograms.front(), PaperSpectrumParticleLabel(isMatter).c_str(), "pe");
    particleLegend->AddEntry(displayFits.front(), "Blast-Wave", "l");
    particleLegend->Draw();
    canvas->Modified();
    canvas->Update();
    return canvas;
}

// The ct distributions in different mother bins may have independent bin
// edges. Overlay their recorded densities directly: never rebin, normalize,
// offset or refit them, and never mutate the authoritative ROOT objects.
struct MotherBinDaughterDistribution {
    std::string label;
    TH1D *corrected{nullptr};
    TF1 *fit{nullptr};
};

inline std::unique_ptr<TCanvas> MakeMergedDaughterDistributionCanvas(
        const std::string &name,
        const std::vector<MotherBinDaughterDistribution> &distributions,
        const std::string &xTitle,
        const std::string &yTitle,
        const std::string &isMatter = "both",
        const PlotLabelConfig &labels = PlotLabelConfig{}) {
    if (distributions.empty())
        throw std::runtime_error("Daughter distribution overview requires at least one mother bin");
    double xmin = std::numeric_limits<double>::infinity();
    double xmax = -std::numeric_limits<double>::infinity();
    double ymin = std::numeric_limits<double>::infinity();
    double ymax = -std::numeric_limits<double>::infinity();
    double positiveMin = std::numeric_limits<double>::infinity();
    bool allPositive = true;
    for (const auto &item : distributions) {
        if (!item.corrected || item.corrected->GetNbinsX() < 1)
            throw std::runtime_error("Missing daughter distribution for " + item.label);
        xmin = std::min(xmin, item.corrected->GetXaxis()->GetXmin());
        xmax = std::max(xmax, item.corrected->GetXaxis()->GetXmax());
        for (int bin = 1; bin <= item.corrected->GetNbinsX(); ++bin) {
            const double y = item.corrected->GetBinContent(bin);
            const double error = item.corrected->GetBinError(bin);
            if (!std::isfinite(y) || !std::isfinite(error) || error < 0.)
                throw std::runtime_error("Nonfinite daughter distribution in " + item.label);
            allPositive = allPositive && y > 0.;
            if (y > 0.) positiveMin = std::min(positiveMin, std::max(1.e-30, y - error));
            ymin = std::min(ymin, y - error);
            ymax = std::max(ymax, y + error);
        }
    }
    if (!(std::isfinite(xmin) && std::isfinite(xmax) && xmax > xmin &&
          std::isfinite(ymin) && std::isfinite(ymax)))
        throw std::runtime_error("Invalid daughter distribution overview range");
    const double xpad = .04 * (xmax - xmin);
    const double ypad = .15 * std::max(1.e-12, ymax - ymin);
    const double low = allPositive ? positiveMin * .35 : ymin - ypad;
    const double high = allPositive ? ymax * 8. : ymax + 3. * ypad;
    auto canvas = std::make_unique<TCanvas>(name.c_str(), "", 1200, 850);
    canvas->SetLogy(allPositive);
    canvas->SetLeftMargin(.14);
    canvas->SetRightMargin(.26);
    canvas->SetTopMargin(.05);
    canvas->SetBottomMargin(.12);
    canvas->SetTicks(1, 1);
    auto *frame = canvas->DrawFrame(xmin >= 0. ? std::max(0., xmin - xpad) : xmin - xpad, low, xmax + xpad, high,
        (";" + xTitle + ";" + yTitle).c_str());
    frame->GetYaxis()->SetTitleOffset(1.55);
    const auto colors = PaperCentralityColors(distributions.size());
    auto *legend = new TLegend(.76, .15, .99, .75);
    legend->SetBit(TObject::kCanDelete);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(std::min(.028, .48 / distributions.size()));
    for (size_t i = 0; i < distributions.size(); ++i) {
        const auto &item = distributions[i];
        if (!item.fit) continue;
        auto *fit = static_cast<TF1 *>(item.fit->Clone((name + "_fit_" + std::to_string(i)).c_str()));
        fit->SetBit(TObject::kCanDelete);
        fit->SetLineColor(colors[i]);
        fit->SetLineStyle(2);
        fit->SetLineWidth(2);
        fit->SetRange(item.corrected->GetXaxis()->GetXmin(), item.corrected->GetXaxis()->GetXmax());
        fit->Draw("SAME");
    }
    for (size_t i = 0; i < distributions.size(); ++i) {
        auto *hist = static_cast<TH1D *>(distributions[i].corrected->Clone((name + "_stat_" + std::to_string(i)).c_str()));
        hist->SetDirectory(nullptr);
        hist->SetBit(TObject::kCanDelete);
        hist->SetStats(false);
        hist->GetListOfFunctions()->Clear();
        hist->SetLineColor(colors[i]);
        hist->SetMarkerColor(colors[i]);
        hist->SetMarkerStyle(isMatter == "antimatter" ? kOpenSquare : isMatter == "matter" ? kFullCircle : kFullDiamond);
        hist->SetMarkerSize(1.05);
        hist->SetLineWidth(2);
        hist->Draw("E SAME");
        legend->AddEntry(hist, distributions[i].label.c_str(), "pe");
    }
    legend->Draw();
    TLatex text;
    text.SetNDC(); text.SetTextFont(42); text.SetTextSize(.026);
    text.DrawLatex(.76, .92, "ALICE");
    text.SetTextSize(.022);
    text.DrawLatex(.76, .88, labels.collisionSystem.c_str());
    text.DrawLatex(.76, .84, labels.collisionEnergy.c_str());
    const std::string particle = isMatter == "both"
        ? "{}^{3}_{#Lambda}H + {}^{3}_{#bar{#Lambda}}#bar{H}"
        : PaperSpectrumParticleLabel(isMatter);
    text.DrawLatex(.76, .79, particle.c_str());
    canvas->Modified(); canvas->Update();
    return canvas;
}

// ROOT's physical paper size is a global export setting rather than a canvas
// property. Apply the PaperDraft landscape size only for this PDF and restore
// it even if the writer throws, leaving all preexisting plot exports intact.
inline void SaveMergedCentralitySpectrumPdf(TCanvas *canvas, const std::string &file) {
    if (!canvas || file.empty())
        throw std::runtime_error("Merged spectrum PDF export requires a canvas and output path");
    Float_t width = 0.0F, height = 0.0F;
    gStyle->GetPaperSize(width, height);
    struct RestorePaperSize {
        TStyle *style;
        Float_t width;
        Float_t height;
        ~RestorePaperSize() { style->SetPaperSize(width, height); }
    } restore{gStyle, width, height};
    gStyle->SetPaperSize(29.7, 21.0);
    canvas->SaveAs(file.c_str());
}

} // namespace UnifiedAnalysis
