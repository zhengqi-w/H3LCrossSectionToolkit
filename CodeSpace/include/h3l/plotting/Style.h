#pragma once

#include "h3l/core/RootTypes.h"

namespace GeneralHelper {

inline void SetDefaultStyle(bool grid = true) {
    gStyle->Reset("Plain");
    gStyle->SetCanvasColor(0);
    gStyle->SetPadColor(0);
    gStyle->SetFrameFillColor(0);
    gStyle->SetStatColor(0);
    gStyle->SetOptStat(0);        // 默认不显示统计框
    gStyle->SetOptTitle(0);
    gStyle->SetLegendBorderSize(0);
    gStyle->SetLegendFillColor(0);
    gStyle->SetPadLeftMargin(0.12);
    gStyle->SetPadRightMargin(0.05);
    gStyle->SetPadTopMargin(0.08);
    gStyle->SetPadBottomMargin(0.12);
    gStyle->SetTitleSize(0.05, "xyz");
    gStyle->SetLabelSize(0.04, "xyz");
    gStyle->SetNdivisions(510, "x");
    gStyle->SetNdivisions(510, "y");
    gStyle->SetLineWidth(2);
    gStyle->SetHistLineWidth(2);
    gStyle->SetGridStyle(3);
    gStyle->SetGridColor(kGray+1);
    gStyle->SetGridWidth(1);
    gStyle->SetPadGridX(grid);
    gStyle->SetPadGridY(grid);
}

// 创建并返回一个 TCanvas，默认 800x600
inline TCanvas* CreateCanvas(const std::string& name = "c",
                             const std::string& title = "Canvas",
                             int width = 800, int height = 600,
                             bool logx = false, bool logy = false, bool logz = false) {
    TCanvas* c = new TCanvas(name.c_str(), title.c_str(), width, height);
    c->cd();
    c->SetTicks(1,1);
    c->SetRightMargin(0.05);
    c->SetLeftMargin(0.12);
    if (logx) c->SetLogx();
    if (logy) c->SetLogy();
    if (logz) c->SetLogz();
    return c;
}

// 在当前画布上添加文本（使用 NDC 坐标）
// x,y 为 NDC 坐标（0-1），默认左上角原点方向
inline TLatex* AddText(double x, double y, const std::string& text,
                       double size = 0.04, int color = kBlack, int align = 11, int font = 42) {
    TLatex* tl = new TLatex(x, y, text.c_str());
    tl->SetTextFont(font);
    tl->SetTextSize(size);
    tl->SetTextColor(color);
    tl->SetNDC();
    tl->SetTextAlign(align);
    tl->Draw();
    return tl;
}

// 在当前画布上添加多行文本（每行向下偏移 lineSpacing）
// lines: 每一行为一个字符串
inline std::vector<TLatex*> AddTextBlock(double x, double y, const std::vector<std::string>& lines,
                                         double size = 0.04, double lineSpacing = 1.1,
                                         int color = kBlack, int align = 11, int font = 42) {
    std::vector<TLatex*> out;
    double curY = y;
    for (const auto& l : lines) {
        TLatex* t = AddText(x, curY, l, size, color, align, font);
        out.push_back(t);
        curY -= size * lineSpacing;
    }
    return out;
}

// 简单绘制 TH1（会将画布切换到 c，如果 c==nullptr 则使用当前画布）
// option 如 "hist", "E", "hist same", 等。
// 若 clearStats 为 true，则临时关闭统计框。
inline void DrawHistogram(TH1* h, const std::string& option = "hist",
                          TCanvas* c = nullptr, int lineColor = kBlack, int fillColor = 0,
                          bool clearStats = true) {
    if (!h) return;
    int prevStat = gStyle->GetOptStat();
    if (clearStats) gStyle->SetOptStat(0);
    if (c) c->cd();
    h->SetLineColor(lineColor);
    if (fillColor != 0) {
        h->SetFillColor(fillColor);
    }
    h->Draw(option.c_str());
    if (clearStats) gStyle->SetOptStat(prevStat);
}

// 创建并返回一个简单的图例
// entries: pair<objPointer, label>
inline TLegend* CreateLegend(double x1 = 0.65, double y1 = 0.65, double x2 = 0.88, double y2 = 0.88,
                             double textSize = 0.03) {
    TLegend* leg = new TLegend(x1, y1, x2, y2);
    leg->SetTextSize(textSize);
    leg->SetFillColor(0);
    leg->SetBorderSize(0);
    return leg;
}

inline bool SaveCanvas(TCanvas* c, const std::string& filename) {
    if (!c) return false;
    std::string path = filename;
    size_t pos = path.find_last_of('/');
    if (pos != std::string::npos) {
        std::string dir = path.substr(0, pos);
        if (gSystem && !gSystem->AccessPathName(dir.c_str())) {
            // exists
        } else if (gSystem) {
            gSystem->mkdir(dir.c_str(), true);
        }
    }
    c->SaveAs(filename.c_str());
    return true;
}

} // namespace GeneralHelper
