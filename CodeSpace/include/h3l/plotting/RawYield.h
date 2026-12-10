#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/plotting/Labels.h"

namespace UnifiedAnalysis {

inline std::unique_ptr<TH1D> MakeRawOverNevtsHist(const std::string &name,
                                                  double rawSum,
                                                  double rawErr,
                                                  double nEvents,
                                                  const std::string &label) {
    auto h = std::make_unique<TH1D>(name.c_str(), ";bin;N_{raw}/N_{ev}", 1, 0.5, 1.5);
    h->SetDirectory(nullptr);
    h->SetStats(false);
    const double val = (nEvents > 0.0) ? rawSum / nEvents : 0.0;
    const double err = (nEvents > 0.0) ? rawErr / nEvents : 0.0;
    h->SetBinContent(1, val);
    h->SetBinError(1, err);
    h->GetXaxis()->SetBinLabel(1, label.c_str());
    return h;
}

inline std::unique_ptr<TCanvas> MakeRawOverNevtsCanvas(const std::string &name,
                                                       TH1D *hist,
                                                       double rawSum,
                                                       double rawErr,
                                                       double nEvents,
                                                       const std::string &label,
                                                       const std::string &periodTag) {
    if (!hist) return nullptr;
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 900, 700);
    c->cd();
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.12);
    c->SetTicks(1, 1);
    hist->SetMarkerStyle(20);
    hist->SetMarkerColor(kBlue + 1);
    hist->SetLineColor(kBlue + 1);
    hist->GetYaxis()->SetTitleOffset(1.4);
    hist->Draw("E1");

    const double x = 0.20;
    double y = 0.80;
    auto addLine = [&](const std::string &text, double yPos) {
        auto *t = new TLatex(x, yPos, text.c_str());
        t->SetNDC();
        t->SetTextSize(0.04);
        t->SetTextFont(42);
        t->Draw();
    };
    addLine(label, y);
    y -= 0.06;
    if (!periodTag.empty()) {
        addLine(periodTag, y);
        y -= 0.06;
    }
    std::ostringstream os;
    os << "N_{ev} = " << nEvents;
    addLine(os.str(), y);
    y -= 0.06;
    os.str("");
    os << "#Sigma raw = " << rawSum;
    addLine(os.str(), y);
    y -= 0.06;
    os.str("");
    const double ratio = (nEvents > 0.0) ? rawSum / nEvents : 0.0;
    const double ratioErr = (nEvents > 0.0) ? rawErr / nEvents : 0.0;
    os << "N_{raw}/N_{ev} = " << ratio << " #pm " << ratioErr;
    addLine(os.str(), y);
    c->Modified();
    c->Update();
    return c;
}

} // namespace UnifiedAnalysis
