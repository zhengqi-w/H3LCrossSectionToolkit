#pragma once

#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TGraph.h>
#include <RooPlot.h>
#include <TH1.h>
#include <TFrame.h>
#include <RooCurve.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <array>
#include <map>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace UnifiedAnalysis {

struct MassFitOverviewPanel {
    std::string label;
    TCanvas *canvas{nullptr};
};

inline std::vector<TGraph *> MakeClippedOverviewCurve(const TGraph &curve,
        double xmin, double xmax, double ymin, double ymax) {
    std::vector<TGraph *> output;
    std::vector<double> xs, ys;
    const auto flush = [&]() {
        if (xs.size() > 1) {
            auto *segment = new TGraph(static_cast<int>(xs.size()), xs.data(), ys.data());
            segment->SetName((std::string(curve.GetName()) + "_overview_segment_" + std::to_string(output.size())).c_str());
            segment->SetLineColor(curve.GetLineColor());
            segment->SetLineStyle(curve.GetLineStyle());
            segment->SetLineWidth(curve.GetLineWidth());
            segment->SetBit(TObject::kCanDelete);
            output.push_back(segment);
        }
        xs.clear(); ys.clear();
    };
    for (int point = 1; point < curve.GetN(); ++point) {
        const double x = curve.GetPointX(point - 1), y = curve.GetPointY(point - 1);
        const double dx = curve.GetPointX(point) - x, dy = curve.GetPointY(point) - y;
        if (!(std::isfinite(x) && std::isfinite(y) && std::isfinite(dx) && std::isfinite(dy))) {
            flush(); continue;
        }
        // Liang-Barsky clips display line segments exactly at the existing
        // axes. ROOT's out-of-range RooCurve closing wings are not painted.
        const std::array<double, 4> p{-dx, dx, -dy, dy};
        const std::array<double, 4> q{x - xmin, xmax - x, y - ymin, ymax - y};
        double first = 0.0, last = 1.0;
        bool visible = true;
        for (size_t edge = 0; edge < p.size(); ++edge) {
            if (p[edge] == 0.0) {
                if (q[edge] < 0.0) visible = false;
            } else if (p[edge] < 0.0) first = std::max(first, q[edge] / p[edge]);
            else last = std::min(last, q[edge] / p[edge]);
        }
        if (!visible || first > last) { flush(); continue; }
        const double x1 = x + first * dx, y1 = y + first * dy;
        const double x2 = x + last * dx, y2 = y + last * dy;
        if (!xs.empty() && (std::abs(xs.back() - x1) > 1.e-12 || std::abs(ys.back() - y1) > 1.e-12)) flush();
        if (xs.empty()) { xs.push_back(x1); ys.push_back(y1); }
        xs.push_back(x2); ys.push_back(y2);
    }
    flush();
    return output;
}

inline std::unique_ptr<TCanvas> MakeMassFitOverviewCanvas(
        const std::string &name, const std::string &title,
        const std::vector<MassFitOverviewPanel> &panels) {
    if (panels.empty()) return nullptr;
    const int columns = std::min(4, static_cast<int>(std::ceil(std::sqrt(panels.size() * 4.0 / 3.0))));
    const int rows = (static_cast<int>(panels.size()) + columns - 1) / columns;
    auto out = std::make_unique<TCanvas>(name.c_str(), title.c_str(), 540 * columns, 420 * rows + 65);
    out->cd();
    TLatex heading;
    heading.SetNDC();
    heading.SetTextFont(42);
    heading.SetTextAlign(22);
    heading.SetTextSize(0.025);
    heading.DrawLatex(0.5, 0.975, title.c_str());
    for (size_t i = 0; i < panels.size(); ++i) {
        out->cd();
        const int column = static_cast<int>(i) % columns;
        const int row = static_cast<int>(i) / columns;
        const double x1 = static_cast<double>(column) / columns;
        const double x2 = static_cast<double>(column + 1) / columns;
        const double y2 = 0.945 * (1.0 - static_cast<double>(row) / rows);
        const double y1 = 0.945 * (1.0 - static_cast<double>(row + 1) / rows);
        auto *pad = new TPad((name + "_panel_" + std::to_string(i)).c_str(), panels[i].label.c_str(), x1, y1, x2, y2);
        pad->SetBit(TObject::kCanDelete);
        pad->Draw();
        pad->cd();
        if (panels[i].canvas) {
            // Repaint independent primitives on a fresh pad. DrawClonePad
            // carries cached top-level clipping coordinates into subpads in
            // some ROOT versions, letting RooCurve segments bleed into other
            // panels. Repainting preserves vector data, fits and annotations.
            auto *source = panels[i].canvas;
            pad->SetLeftMargin(source->GetLeftMargin());
            pad->SetRightMargin(source->GetRightMargin());
            pad->SetTopMargin(source->GetTopMargin());
            pad->SetBottomMargin(source->GetBottomMargin());
            pad->SetTicks(source->GetTickx(), source->GetTicky());
            pad->SetLogx(source->GetLogx());
            pad->SetLogy(source->GetLogy());
            pad->SetLogz(source->GetLogz());
            pad->SetGridx(source->GetGridx());
            pad->SetGridy(source->GetGridy());
            pad->Range(source->GetX1(), source->GetY1(), source->GetX2(), source->GetY2());
            pad->RangeAxis(source->GetUxmin(), source->GetUymin(), source->GetUxmax(), source->GetUymax());
            bool haveFrame = false;
            double xmin = source->GetUxmin(), xmax = source->GetUxmax();
            double ymin = source->GetUymin(), ymax = source->GetUymax();
            std::map<TObject *, TObject *> displayObjects;
            for (auto *link = source->GetListOfPrimitives()->FirstLink(); link; link = link->Next()) {
                auto *object = link->GetObject();
                if (!object || object->InheritsFrom(TFrame::Class())) continue;
                if (auto *curve = dynamic_cast<RooCurve *>(object)) {
                    const auto segments = MakeClippedOverviewCurve(*curve, xmin, xmax, ymin, ymax);
                    for (auto *segment : segments) segment->Draw("L SAME");
                    if (!segments.empty()) displayObjects[object] = segments.front();
                    continue;
                }
                auto *clone = object->Clone();
                if (!clone) continue;
                clone->SetBit(TObject::kCanDelete);
                displayObjects[object] = clone;
                if (auto *histogram = dynamic_cast<TH1 *>(clone)) {
                    histogram->SetDirectory(nullptr);
                    // A stored title annotation is copied below with its
                    // original geometry, so do not create a second title.
                    histogram->SetTitle("");
                    if (!haveFrame) {
                        xmin = histogram->GetXaxis()->GetXmin();
                        xmax = histogram->GetXaxis()->GetXmax();
                        ymin = histogram->GetMinimum();
                        ymax = histogram->GetMaximum();
                        // RooPlot's stored first histogram uses FUNC after a
                        // cached TFrame. Build fresh axes rather than copying
                        // that top-level frame into a panel.
                        histogram->Draw("AXIS");
                        haveFrame = true;
                        continue;
                    }
                }
                if (auto *legend = dynamic_cast<TLegend *>(clone)) {
                    TIter nextEntry(legend->GetListOfPrimitives());
                    while (auto *entry = dynamic_cast<TLegendEntry *>(nextEntry())) {
                        const auto found = displayObjects.find(entry->GetObject());
                        if (found != displayObjects.end()) entry->SetObject(found->second);
                    }
                }
                clone->Draw(link->GetOption());
            }
            // DrawClonePad places RooCurve/RooHist objects directly on the
            // target pad in addition to any retained RooPlot. Preserve vector
            // graphics, but clip each cloned graph to its own fit frame.
            pad->SetBit(TPad::kClipFrame);
            TIter next(pad->GetListOfPrimitives());
            while (auto *object = next()) {
                if (auto *graph = dynamic_cast<TGraph *>(object))
                    graph->SetBit(TGraph::kClipFrame);
                if (auto *frame = dynamic_cast<RooPlot *>(object)) {
                    for (int item = 0; item < frame->numItems(); ++item) {
                        if (auto *graph = dynamic_cast<TGraph *>(frame->getObject(item)))
                            graph->SetBit(TGraph::kClipFrame);
                    }
                }
            }
            pad->Modified();
        } else {
            TLatex missing;
            missing.SetNDC(); missing.SetTextFont(42); missing.SetTextAlign(22);
            missing.SetTextSize(0.06); missing.SetTextColor(kRed + 1);
            missing.DrawLatex(0.5, 0.55, panels[i].label.c_str());
            missing.DrawLatex(0.5, 0.43, "Mass fit unavailable");
        }
    }
    out->cd(); out->Modified(); out->Update();
    return out;
}

} // namespace UnifiedAnalysis
