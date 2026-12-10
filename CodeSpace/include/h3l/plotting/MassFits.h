#pragma once

#include "h3l/plotting/RootPlotTypes.h"
#include "h3l/plotting/Labels.h"

namespace UnifiedAnalysis {

inline std::unique_ptr<TCanvas> MakeDecoratedFitCanvas(const std::string &name,
                                                        RooPlot *frame,
                                                        bool isMc,
                                                        const PlotLabelConfig &labelCfg,
                                                        const std::string &isMatter,
                                                        double nEvents,
                                                        const TrailAnnotationInfo &trail = TrailAnnotationInfo{}) {
    auto c = std::make_unique<TCanvas>(name.c_str(), name.c_str(), 960, 720);
    if (!frame) return c;

    c->cd();
    c->SetTicks(1, 1);
    if (frame->GetXaxis()) {
        frame->GetXaxis()->SetTitle(BuildMassXAxisTitle(isMatter).c_str());
    }
    frame->Draw();
    auto legend = MakeFitLegend(frame, isMc);
    if (legend) legend->DrawClone();
    DrawHeaderText(labelCfg, isMatter, nEvents);
    DrawTrailAnnotation(trail);
    c->Modified();
    c->Update();
    return c;
}

} // namespace UnifiedAnalysis
