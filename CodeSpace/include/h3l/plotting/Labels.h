#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/fitting/GaussianUncertainty.h"

namespace UnifiedAnalysis {

struct PlotLabelConfig {
    bool usePerformance{false};
    std::string performanceLabel;
    std::string period;
    std::string periodMark;
    std::string collisionSystem;
    std::string collisionEnergy;
};

struct TrailAnnotationInfo {
    std::string bkgFunc;
    std::string sigFunc;
    double bdtScore{0.0};
    double bdtEff{0.0};
    bool enabled{false};
};

inline double ComputeGaussianChi2Ndf(TF1 *f) {
    if (!f || f->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    return f->GetChisquare() / static_cast<double>(f->GetNDF());
}

inline bool AcceptSystematicGaussianFit(const TFitResultPtr &fitRes,
                                          TF1 *f,
                                          const TH1 *histogram,
                                          double maxChi2Ndf,
                                          GaussianUncertaintyDecision *decision = nullptr) {
    const auto evaluated = EvaluateGaussianUncertainty(fitRes, f, histogram, maxChi2Ndf);
    if (decision) *decision = evaluated;
    return evaluated.accepted;
}

inline std::string BuildDecayString(const std::string &isMatter) {
    if (isMatter == "matter") {
        return "{}^{3}_{#Lambda}H #rightarrow ^{3}He+#pi^{-}";
    }
    if (isMatter == "antimatter") {
        return "{}^{3}_{#bar{#Lambda}}#bar{H} #rightarrow ^{3}#bar{He}+#pi^{+}";
    }
    if (isMatter == "both") {
        return "{}^{3}_{#Lambda}H + {}^{3}_{#bar{#Lambda}}#bar{H} #rightarrow ^{3}He + #pi^{-} (^{3}#bar{He} + #pi^{+})";
    }
    return std::string();
}

inline std::string BuildMassXAxisTitle(const std::string &isMatter) {
    if (isMatter == "matter") {
        return "M(^{3}He+#pi^{-}) (GeV/c^{2})";
    }
    if (isMatter == "antimatter") {
        return "M(^{3}#bar{He}+#pi^{+}) (GeV/c^{2})";
    }
    return "M(^{3}He+#pi^{-}, ^{3}#bar{He}+#pi^{+}) (GeV/c^{2})";
}

inline std::string BuildCentralityText(const std::string &tag) {
    if (tag.rfind("cen_", 0) == 0 && tag.size() > 4) {
        std::string range = tag.substr(4);
        for (char &ch : range) {
            if (ch == '_') ch = '-';
        }
        return "CentralityFT0C " + range + "%";
    }
    return std::string();
}

inline std::string BuildEventLine(double nEvents) {
    std::ostringstream os;
    os << "N_{ev} = " << std::scientific << std::setprecision(2) << nEvents;
    return os.str();
}

inline std::vector<std::string> BuildExperimentLines(const PlotLabelConfig &cfg) {
    std::vector<std::string> lines;
    std::string coll;
    if (!cfg.collisionSystem.empty()) coll += cfg.collisionSystem;
    if (!cfg.collisionEnergy.empty()) {
        if (!coll.empty()) coll += " ";
        coll += cfg.collisionEnergy;
    }

    if (cfg.usePerformance) {
        if (!cfg.performanceLabel.empty()) lines.push_back(cfg.performanceLabel);
    } else {
        std::string periodLine;
        if (!cfg.period.empty()) periodLine += cfg.period;
        if (!cfg.periodMark.empty()) {
            if (!periodLine.empty()) periodLine += "_";
            periodLine += cfg.periodMark;
        }
        if (!periodLine.empty()) lines.push_back(periodLine);
    }
    if (!coll.empty()) lines.push_back(coll);
    return lines;
}

inline TObject *FindPlotObject(RooPlot *frame, const char *name) {
    if (!frame || !name) return nullptr;
    return frame->findObject(name);
}

inline std::unique_ptr<TLegend> MakeFitLegend(RooPlot *frame, bool isMc) {
    if (!frame) return nullptr;
    const auto entries = isMc ? std::vector<std::tuple<const char *, const char *, const char *>>{
                                    {"mc", "MC", "l"},
                                    {"sig_fit_mc", "Signal (MC)", "l"}}
                              : std::vector<std::tuple<const char *, const char *, const char *>>{
                                    {"data", "Data", "lep"},
                                    {"total", "Total fit", "l"},
                                    {"bkg", "Background", "l"},
                                    {"sig", "Signal", "l"}};

    auto legend = std::make_unique<TLegend>(0.14, 0.50, 0.50, 0.70);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.035);

    bool added = false;
    for (const auto &[name, label, option] : entries) {
        if (auto *obj = FindPlotObject(frame, name)) {
            legend->AddEntry(obj, label, option);
            added = true;
        }
    }
    if (!added) return nullptr;
    return legend;
}

inline void DrawHeaderText(const PlotLabelConfig &cfg,
                           const std::string &isMatter,
                           double nEvents) {
    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.035);
    latex.SetTextAlign(11);
    latex.SetTextColor(kBlack);

    double x = 0.15;
    double y = 0.85;
    const auto expLines = BuildExperimentLines(cfg);
    for (const auto &line : expLines) {
        latex.DrawLatex(x, y, line.c_str());
        y -= 0.045;
    }

    const std::string decay = BuildDecayString(isMatter);
    if (!decay.empty()) {
        latex.DrawLatex(x, y, decay.c_str());
        y -= 0.045;
    }

    const std::string nev = BuildEventLine(nEvents);
    latex.DrawLatex(x, y, nev.c_str());
}

inline void DrawTrailAnnotation(const TrailAnnotationInfo &trail) {
    if (!trail.enabled) return;
    auto pave = std::make_unique<TPaveText>(0.58, 0.12, 0.88, 0.28, "NDC");
    pave->SetBorderSize(0);
    pave->SetFillStyle(0);
    pave->SetTextAlign(12);
    pave->SetTextFont(42);
    pave->SetTextSize(0.03);
    pave->AddText(Form("Bkg: %s", trail.bkgFunc.c_str()));
    pave->AddText(Form("Sig: %s", trail.sigFunc.c_str()));
    pave->AddText(Form("BDT cut: %.4f", trail.bdtScore));
    pave->AddText(Form("BDT eff: %.3f", trail.bdtEff));
    pave->DrawClone();
}

} // namespace UnifiedAnalysis
