#pragma once

#include "RatioGlobalSummary.h" // Historical pol1 readers/helpers remain available.
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

namespace UnifiedAnalysis { namespace {

struct RatioGlobalPol0VariationFit {
    std::string key, reason;
    int availablePoints{0};
    bool accepted{false};
    RatioGlobalPol0Result fit;
};

std::vector<RatioGlobalPol0VariationFit> FitRatioGlobalPol0Variations(
    const std::vector<RatioGlobalPoint> &points, const std::vector<RatioGlobalVariationMap> &byPoint) {
    if (byPoint.size() != points.size()) throw std::runtime_error("Global constant variation coverage differs from nominal points");
    const auto complete = CoherentRatioVariationKeys(byPoint);
    const std::set<std::string> completeKeys(complete.begin(), complete.end());
    std::set<std::string> allKeys;
    for (const auto &point : byPoint) for (const auto &entry : point) allKeys.insert(entry.first);
    std::vector<RatioGlobalPol0VariationFit> rows;
    for (const auto &key : allKeys) {
        RatioGlobalPol0VariationFit row; row.key = key;
        for (const auto &point : byPoint) {
            const auto value = point.find(key);
            if (value != point.end() && std::isfinite(value->second) && value->second > 0.0) ++row.availablePoints;
        }
        if (!completeKeys.count(key)) row.reason = "incomplete_or_invalid_point";
        else {
            row.fit = FitRatioGlobalPol0(points, RatioVariationValues(byPoint, key));
            row.accepted = row.fit.valid;
            row.reason = row.accepted ? "accepted" : "unreliable_constant_fit";
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

void WriteRatioGlobalPol0InputAudit(const std::vector<RatioGlobalPoint> &points,
                                    const std::vector<RatioGlobalVariationMap> &selection,
                                    const std::vector<RatioGlobalVariationMap> &absorption,
                                    const RatioGlobalPol0Result &nominal,
                                    TDirectory *outDir, const std::filesystem::path &outputDirectory) {
    outDir->cd();
    TTree tree("ratio_global_pol0_points", "All uncompressed split ratios used by the one-parameter global constant fit");
    tree.SetDirectory(nullptr);
    std::string label;
    double centralityLow, centralityHigh, ptLow, ptHigh, ratio, statError, prediction, pull, contribution;
    tree.Branch("label", &label); tree.Branch("centrality_low", &centralityLow); tree.Branch("centrality_high", &centralityHigh);
    tree.Branch("pt_low", &ptLow); tree.Branch("pt_high", &ptHigh); tree.Branch("ratio", &ratio);
    tree.Branch("stat_error", &statError); tree.Branch("bin_average_prediction", &prediction);
    tree.Branch("pull", &pull); tree.Branch("chi2_contribution", &contribution);
    std::ofstream csv(outputDirectory / "global_pol0_points.csv");
    csv << std::setprecision(17) << "label,centrality_low,centrality_high,pt_low,pt_high,ratio,stat_error,prediction,pull,chi2_contribution\n";
    for (const auto &point : points) {
        label = point.label; centralityLow = point.centralityLow; centralityHigh = point.centralityHigh;
        ptLow = point.ptLow; ptHigh = point.ptHigh; ratio = point.ratio; statError = point.statError;
        prediction = nominal.value; pull = (ratio - prediction) / statError; contribution = pull * pull;
        tree.Fill();
        csv << RatioGlobalCsvField(label) << ',' << centralityLow << ',' << centralityHigh << ',' << ptLow << ',' << ptHigh
            << ',' << ratio << ',' << statError << ',' << prediction << ',' << pull << ',' << contribution << '\n';
    }
    tree.Write(tree.GetName(), TObject::kOverwrite);
    TTree raw("ratio_global_pol0_variation_points", "Raw paired ratio variations before complete-point constant fits");
    raw.SetDirectory(nullptr);
    std::string source, key;
    raw.Branch("source", &source); raw.Branch("variation_key", &key); raw.Branch("label", &label);
    raw.Branch("ratio", &ratio); raw.Branch("nominal_stat_error", &statError);
    for (int is = 0; is < 2; ++is) {
        source = is == 0 ? "selection" : "absorption";
        const auto &maps = is == 0 ? selection : absorption;
        for (size_t ip = 0; ip < points.size(); ++ip) {
            label = points[ip].label; statError = points[ip].statError;
            for (const auto &entry : maps.at(ip)) { key = entry.first; ratio = entry.second; raw.Fill(); }
        }
    }
    raw.Write(raw.GetName(), TObject::kOverwrite);
}

void WriteRatioGlobalPol0VariationAudit(const std::vector<RatioGlobalPol0VariationFit> &selection,
                                        const std::vector<RatioGlobalPol0VariationFit> &absorption,
                                        TDirectory *outDir, const std::filesystem::path &outputDirectory) {
    outDir->cd();
    TTree tree("ratio_global_pol0_variation_fits", "Constant fits to complete coherent raw ratio variations");
    tree.SetDirectory(nullptr);
    std::string source, key, reason;
    bool accepted;
    int availablePoints, npoints, ndf, status, covarianceStatus;
    double value, variance, statError, chi2;
    tree.Branch("source", &source); tree.Branch("variation_key", &key); tree.Branch("reason", &reason);
    tree.Branch("accepted", &accepted); tree.Branch("available_points", &availablePoints);
    tree.Branch("npoints", &npoints); tree.Branch("ndf", &ndf); tree.Branch("status", &status);
    tree.Branch("covariance_status", &covarianceStatus); tree.Branch("R0", &value);
    tree.Branch("variance", &variance); tree.Branch("stat_error", &statError); tree.Branch("chi2", &chi2);
    std::ofstream csv(outputDirectory / "global_pol0_variation_fits.csv");
    csv << std::setprecision(17) << "source,variation_key,reason,accepted,available_points,npoints,ndf,status,covariance_status,R0,variance,stat_error,chi2\n";
    for (int is = 0; is < 2; ++is) {
        source = is == 0 ? "selection" : "absorption";
        const auto &rows = is == 0 ? selection : absorption;
        for (const auto &row : rows) {
            key = row.key; reason = row.reason; accepted = row.accepted; availablePoints = row.availablePoints;
            npoints = row.fit.npoints; ndf = row.fit.fitResult ? row.fit.ndf : -1;
            status = row.fit.status; covarianceStatus = row.fit.covarianceStatus;
            value = variance = statError = chi2 = std::numeric_limits<double>::quiet_NaN();
            if (row.fit.fitResult) { value = row.fit.value; variance = row.fit.variance; statError = row.fit.statError; chi2 = row.fit.chi2; }
            tree.Fill();
            csv << RatioGlobalCsvField(source) << ',' << RatioGlobalCsvField(key) << ',' << RatioGlobalCsvField(reason)
                << ',' << accepted << ',' << availablePoints << ',' << npoints << ',' << ndf << ',' << status << ',' << covarianceStatus
                << ',' << value << ',' << variance << ',' << statError << ',' << chi2 << '\n';
        }
    }
    tree.Write(tree.GetName(), TObject::kOverwrite);
}

struct RatioGlobalPol0Systematics {
    double selection{0.0}, absorption{0.0}, total{0.0};
};

RatioGlobalPol0Systematics DrawRatioGlobalPol0Systematics(
    const RatioGlobalPol0Result &nominal, const std::vector<RatioGlobalPol0VariationFit> &selection,
    const std::vector<RatioGlobalPol0VariationFit> &absorption,
    double gaussianMaxChi2Ndf, double absorptionLength, bool selectionEnabled, bool absorptionEnabled,
    TDirectory *outDir, const std::filesystem::path &pdfDir) {
    RatioGlobalPol0Systematics result;
    if (selectionEnabled) {
        std::vector<double> values;
        for (const auto &row : selection) if (row.accepted) values.push_back(row.fit.value);
        auto histogram = MakeValueDistribution("h_matter_antimatter_ratio_global_pol0_trails", "Global shared R_{0}",
                                                values, nominal.value, nominal.statError);
        result.selection = DrawGaussianToyDistribution(histogram.get(), nominal.value, nominal.statError, gaussianMaxChi2Ndf,
            "c_matter_antimatter_ratio_global_pol0_trails", "Global shared R_{0}", "Coherent trials: all split ratio points", outDir, pdfDir);
    }
    if (absorptionEnabled) {
        std::vector<const RatioGlobalPol0VariationFit *> accepted;
        for (const auto &row : absorption) if (row.accepted) accepted.push_back(&row);
        auto histogram = std::make_unique<TH1D>("h_matter_antimatter_ratio_global_pol0_absorption_scan",
            ";Absorption cross-section assumption;Global shared R_{0}", static_cast<int>(accepted.size()), .5, accepted.size() + .5);
        histogram->SetDirectory(nullptr); histogram->SetStats(false);
        double low = std::numeric_limits<double>::infinity(), high = -low;
        for (size_t i = 0; i < accepted.size(); ++i) {
            const auto &row = *accepted[i]; histogram->SetBinContent(static_cast<int>(i + 1), row.fit.value);
            histogram->GetXaxis()->SetBinLabel(static_cast<int>(i + 1), row.key.c_str());
            low = std::min(low, row.fit.value); high = std::max(high, row.fit.value);
        }
        const double length = absorptionLength > 0.0 ? absorptionLength : .5;
        result.absorption = length * (high - low);
        const double yLow = std::min(low, nominal.value - nominal.statError), yHigh = std::max(high, nominal.value + nominal.statError);
        const double margin = .25 * std::max(yHigh - yLow, nominal.statError);
        histogram->SetMinimum(yLow - margin); histogram->SetMaximum(yHigh + margin);
        histogram->SetLineColor(kAzure + 2); histogram->SetLineWidth(2); histogram->SetMarkerStyle(20);
        auto canvas = std::make_unique<TCanvas>("c_matter_antimatter_ratio_global_pol0_absorption_scan", "Global constant absorption scan", 1000, 750);
        canvas->SetLeftMargin(.14); canvas->SetBottomMargin(.20); histogram->Draw("HIST P");
        TLine line(.5, nominal.value, accepted.size() + .5, nominal.value); line.SetLineStyle(2); line.Draw("SAME");
        TLatex text; text.SetNDC(); text.SetTextSize(.034);
        text.DrawLatex(.18, .86, Form("Global R_{0} absorption syst. = %.4g (#times %.2g envelope)", result.absorption, length));
        outDir->cd(); histogram->Write(histogram->GetName(), TObject::kOverwrite); canvas->Write(canvas->GetName(), TObject::kOverwrite);
        canvas->SaveAs((pdfDir / (std::string(canvas->GetName()) + ".pdf")).string().c_str());
    }
    result.total = std::hypot(result.selection, result.absorption);
    return result;
}

void DrawRatioGlobalPol0Publication(const std::vector<RatioGlobalPoint> &points,
                                     const RatioGlobalPol0Result &fit, const RatioGlobalPol0Systematics &systematics,
                                     TH1D *localStat, TH1D *localSys, TF1 *function, const PlotLabelConfig &labels,
                                     TDirectory *outDir, const std::filesystem::path &pdfDir) {
    const double xMin = localStat->GetXaxis()->GetXmin(), xMax = localStat->GetXaxis()->GetXmax();
    TGraphErrors allPoints;
    allPoints.SetName("g_matter_antimatter_ratio_global_pol0_all_points");
    for (const auto &point : points) {
        const int index = allPoints.GetN(); allPoints.SetPoint(index, .5 * (point.centralityLow + point.centralityHigh), point.ratio);
        allPoints.SetPointError(index, 0., point.statError);
    }
    // The uncompressed observations remain auditable in ROOT, but are not drawn.
    TGraphErrors summaries;
    summaries.SetName("g_matter_antimatter_ratio_global_pol0_local_summaries");
    summaries.SetMarkerStyle(20); summaries.SetMarkerSize(1.1); summaries.SetLineWidth(2);
    double yLow = std::min({1., fit.value - fit.statError, fit.value - systematics.total});
    double yHigh = std::max({1., fit.value + fit.statError, fit.value + systematics.total});
    std::vector<std::unique_ptr<TBox>> boxes;
    for (int ib = 1; ib <= localStat->GetNbinsX(); ++ib) {
        const double x = localStat->GetBinCenter(ib), y = localStat->GetBinContent(ib), stat = localStat->GetBinError(ib);
        const int index = summaries.GetN(); summaries.SetPoint(index, x, y); summaries.SetPointError(index, 0., stat);
        const double sys = localSys ? std::max(std::abs(localSys->GetBinContent(ib)), std::abs(localSys->GetBinError(ib))) : 0.;
        yLow = std::min(yLow, y - std::hypot(stat, sys)); yHigh = std::max(yHigh, y + std::hypot(stat, sys));
        auto box = std::make_unique<TBox>(x - .11 * localStat->GetBinWidth(ib), y - sys, x + .11 * localStat->GetBinWidth(ib), y + sys);
        box->SetFillStyle(0); box->SetLineColor(kBlack); boxes.push_back(std::move(box));
    }
    TGraphErrors statBand(2), sysBand(2);
    statBand.SetName("g_matter_antimatter_ratio_global_pol0_stat_band");
    sysBand.SetName("g_matter_antimatter_ratio_global_pol0_syst_band");
    statBand.SetFillStyle(1001); statBand.SetFillColor(kAzure - 9); statBand.SetLineColor(kAzure - 9);
    sysBand.SetFillStyle(3004); sysBand.SetFillColor(kOrange + 7); sysBand.SetLineColor(kOrange + 7);
    for (int i = 0; i < 2; ++i) {
        const double x = i == 0 ? xMin : xMax;
        statBand.SetPoint(i, x, fit.value); statBand.SetPointError(i, 0., fit.statError);
        sysBand.SetPoint(i, x, fit.value); sysBand.SetPointError(i, 0., systematics.total);
    }
    auto canvas = std::make_unique<TCanvas>("c_matter_antimatter_ratio_vs_centrality", "Global shared constant ratio", 1050, 850);
    canvas->SetLeftMargin(.13); canvas->SetRightMargin(.035); canvas->SetBottomMargin(.13); canvas->SetTopMargin(.045); canvas->SetTicks(1, 1);
    TH1D frame("h_ratio_global_pol0_frame", ";Centrality (%);Antimatter / matter", 90, xMin, xMax);
    frame.SetDirectory(nullptr); frame.SetStats(false); const double span = std::max(.12, yHigh - yLow);
    frame.SetMinimum(std::max(0., yLow - .42 * span)); frame.SetMaximum(yHigh + .55 * span);
    frame.GetXaxis()->SetTitleSize(.045); frame.GetYaxis()->SetTitleSize(.044); frame.Draw("AXIS");
    TLine unity(xMin, 1., xMax, 1.); unity.SetLineStyle(7); unity.SetLineColor(kGray + 2); unity.Draw("SAME");
    statBand.Draw("3 SAME"); sysBand.Draw("3 SAME");
    for (auto &box : boxes) box->Draw("SAME");
    summaries.Draw("PZ SAME"); function->SetLineColor(kAzure + 2); function->SetLineWidth(3); function->Draw("SAME"); frame.Draw("AXIS SAME");
    TLatex text; text.SetNDC(); text.SetTextSize(.036); text.DrawLatex(.16, .91, "#bf{ALICE} Work in Progress");
    const std::string collision = labels.collisionSystem + (labels.collisionEnergy.empty() ? "" : ", " + labels.collisionEnergy);
    text.SetTextSize(.030); text.DrawLatex(.16, .865, collision.c_str());
    const bool merged = labels.period.find("LHC23") != std::string::npos && labels.period.find("LHC24") != std::string::npos && labels.period.find("LHC25") != std::string::npos;
    text.DrawLatex(.16, .825, merged ? "LHC23 + LHC24 + LHC25" : labels.period.c_str());
    TLegend legend(.55, .755, .95, .925); legend.SetBorderSize(0); legend.SetFillStyle(0); legend.SetTextSize(.027);
    legend.AddEntry(&summaries, "Local pol0 summaries (stat.)", "lep");
    if (!boxes.empty()) legend.AddEntry(boxes.front().get(), "Local summary syst.", "l");
    legend.AddEntry(function, "Global constant fit to all points", "l"); legend.AddEntry(&statBand, "Global stat. band", "f"); legend.AddEntry(&sysBand, "Global syst. band", "f"); legend.Draw();
    TPaveText result(.16, .145, .86, .285, "NDC"); result.SetFillStyle(0); result.SetBorderSize(0); result.SetTextAlign(12); result.SetTextSize(.031);
    result.AddText(Form("R_{0} = %.4g #pm %.3g (stat.) #pm %.3g (syst.)", fit.value, fit.statError, systematics.total));
    result.AddText(Form("#chi^{2}/NDF = %.3g/%d, p = %.3g; N = %d", fit.chi2, fit.ndf, fit.fitResult->Prob(), fit.npoints));
    result.AddText("One shared constant; no centrality dependence assumed"); result.Draw();
    outDir->cd(); allPoints.Write(allPoints.GetName(), TObject::kOverwrite); summaries.Write(summaries.GetName(), TObject::kOverwrite);
    statBand.Write(statBand.GetName(), TObject::kOverwrite); sysBand.Write(sysBand.GetName(), TObject::kOverwrite);
    canvas->Write(canvas->GetName(), TObject::kOverwrite); canvas->SaveAs((pdfDir / (std::string(canvas->GetName()) + ".pdf")).string().c_str());
}

void DrawRatioGlobalPol0LocalCanvas(TH1D *ratio, TH1D *ratioSys, TF1 *localPol0, double localSystematic,
                                  const RatioGlobalPol0Result &joint, double globalSystematic, const std::string &group,
                                  const PlotLabelConfig &labels, TDirectory *outDir,
                                  const std::filesystem::path &pdfDir) {
    if (!ratio || !localPol0 || !joint.valid || !outDir) throw std::runtime_error("Incomplete local ratio comparison inputs");
    const double xMin = ratio->GetXaxis()->GetXmin(), xMax = ratio->GetXaxis()->GetXmax();
    const double local = localPol0->GetParameter(0), localStat = std::abs(localPol0->GetParError(0));
    double yMin = std::min({1.0, local - localStat, local - localSystematic, joint.value - globalSystematic});
    double yMax = std::max({1.0, local + localStat, local + localSystematic, joint.value + globalSystematic});
    for (int ib = 1; ib <= ratio->GetNbinsX(); ++ib) {
        const double sys = ratioSys ? std::max(std::abs(ratioSys->GetBinContent(ib)), std::abs(ratioSys->GetBinError(ib))) : 0.0;
        yMin = std::min(yMin, ratio->GetBinContent(ib) - std::hypot(ratio->GetBinError(ib), sys));
        yMax = std::max(yMax, ratio->GetBinContent(ib) + std::hypot(ratio->GetBinError(ib), sys));
    }
    TGraphErrors localStatBand(2), localSysBand(2), jointSysBand(2);
    localStatBand.SetName("g_matter_antimatter_ratio_local_pol0_stat_band");
    localSysBand.SetName("g_matter_antimatter_ratio_local_pol0_syst_band");
    jointSysBand.SetName("g_matter_antimatter_ratio_global_pol0_syst_band");
    localStatBand.SetFillStyle(1001); localStatBand.SetFillColor(kRed - 9); localStatBand.SetLineColor(kRed - 9);
    localSysBand.SetFillStyle(3005); localSysBand.SetFillColor(kRed + 1); localSysBand.SetLineColor(kRed + 1);
    jointSysBand.SetFillStyle(3004); jointSysBand.SetFillColor(kOrange + 7); jointSysBand.SetLineColor(kOrange + 7);
    for (int i = 0; i < 2; ++i) {
        const double x = i == 0 ? xMin : xMax;
        localStatBand.SetPoint(i, x, local); localStatBand.SetPointError(i, 0.0, localStat);
        localSysBand.SetPoint(i, x, local); localSysBand.SetPointError(i, 0.0, localSystematic);
        jointSysBand.SetPoint(i, x, joint.value); jointSysBand.SetPointError(i, 0.0, globalSystematic);
    }
    TF1 jointLine("f_matter_antimatter_ratio_global_pol0_prediction", "pol0", xMin, xMax);
    jointLine.SetTitle("Global shared constant prediction; not an independent local fit");
    jointLine.SetParameter(0, joint.value); jointLine.SetParError(0, joint.statError);
    jointLine.SetLineColor(kAzure + 2); jointLine.SetLineStyle(7); jointLine.SetLineWidth(3);
    localPol0->SetLineColor(kRed + 1); localPol0->SetLineStyle(1); localPol0->SetLineWidth(2);
    auto canvas = std::make_unique<TCanvas>(("c_matter_antimatter_ratio_" + SanitizeName(group)).c_str(), "Local and global constant ratios", 1050, 820);
    canvas->SetLeftMargin(.13); canvas->SetRightMargin(.035); canvas->SetBottomMargin(.13); canvas->SetTopMargin(.045); canvas->SetTicks(1, 1);
    TH1D frame("h_ratio_comparison_frame", ";#it{p}_{T} (GeV/#it{c});Antimatter / matter", 100, xMin, xMax);
    frame.SetDirectory(nullptr); frame.SetStats(false);
    const double span = std::max(.12, yMax - yMin); frame.SetMinimum(std::max(0.0, yMin - .40 * span)); frame.SetMaximum(yMax + .60 * span);
    frame.GetXaxis()->SetTitleSize(.045); frame.GetYaxis()->SetTitleSize(.044); frame.Draw("AXIS");
    TLine unity(xMin, 1.0, xMax, 1.0); unity.SetLineStyle(7); unity.SetLineColor(kGray + 2); unity.Draw("SAME");
    localStatBand.Draw("3 SAME"); localSysBand.Draw("3 SAME"); jointSysBand.Draw("3 SAME");
    std::vector<std::unique_ptr<TBox>> pointBoxes;
    for (int ib = 1; ratioSys && ib <= ratio->GetNbinsX(); ++ib) {
        const double error = std::max(std::abs(ratioSys->GetBinContent(ib)), std::abs(ratioSys->GetBinError(ib)));
        const double x = ratio->GetBinCenter(ib), y = ratio->GetBinContent(ib), dx = .18 * ratio->GetBinWidth(ib);
        auto box = std::make_unique<TBox>(x - dx, y - error, x + dx, y + error);
        box->SetFillStyle(0); box->SetLineColor(kBlack); box->Draw("SAME"); pointBoxes.push_back(std::move(box));
    }
    ratio->SetMarkerStyle(20); ratio->SetMarkerColor(kBlack); ratio->SetLineColor(kBlack); ratio->Draw("E1 X0 SAME");
    localPol0->Draw("SAME"); jointLine.Draw("SAME"); frame.Draw("AXIS SAME");
    TLegend legend(.51, .725, .95, .925); legend.SetNColumns(2); legend.SetTextSize(.024); legend.SetBorderSize(0); legend.SetFillStyle(0);
    legend.AddEntry(ratio, "Ratios (stat.)", "lep"); if (!pointBoxes.empty()) legend.AddEntry(pointBoxes.front().get(), "Point syst.", "l");
    legend.AddEntry(localPol0, "Local pol0", "l"); legend.AddEntry(&localStatBand, "Local stat.", "f");
    legend.AddEntry(&localSysBand, "Local syst.", "f"); legend.AddEntry(&jointLine, "Global R_{0}", "l"); legend.AddEntry(&jointSysBand, "Global syst.", "f"); legend.Draw();
    TLatex text; text.SetNDC(); text.SetTextSize(.035); text.DrawLatex(.16, .91, "#bf{ALICE} Work in Progress");
    text.SetTextSize(.029); text.DrawLatex(.16, .865, group.c_str());
    const bool merged = labels.period.find("LHC23") != std::string::npos && labels.period.find("LHC24") != std::string::npos && labels.period.find("LHC25") != std::string::npos;
    text.DrawLatex(.16, .825, merged ? "LHC23 + LHC24 + LHC25" : labels.period.c_str());
    TPaveText result(.16, .145, .85, .285, "NDC"); result.SetFillStyle(0); result.SetBorderSize(0); result.SetTextAlign(12); result.SetTextSize(.028);
    result.AddText(Form("Local pol0 = %.4g #pm %.3g (stat.) #pm %.3g (syst.)", local, localStat, localSystematic));
    result.AddText(Form("Global R_{0} = %.4g #pm %.3g (stat.) #pm %.3g (syst.)", joint.value, joint.statError, globalSystematic));
    result.AddText("One global constant fitted to all split ratio points"); result.Draw();
    outDir->cd();
    localStatBand.Write(localStatBand.GetName(), TObject::kOverwrite); localSysBand.Write(localSysBand.GetName(), TObject::kOverwrite);
    jointSysBand.Write(jointSysBand.GetName(), TObject::kOverwrite); jointLine.Write(jointLine.GetName(), TObject::kOverwrite);
    canvas->Write(canvas->GetName(), TObject::kOverwrite); canvas->SaveAs((pdfDir / (std::string(canvas->GetName()) + ".pdf")).string().c_str());
}


void DrawRatioGlobalPol0LocalComparisons(const std::vector<RatioGlobalPoint> &points,
                                         const RatioGlobalPol0Result &fit, double globalSystematic,
                                         TH1D *summary, TH1D *summarySys, const PlotLabelConfig &labels,
                                         TDirectory *localInputs, TDirectory *outDir,
                                         const std::filesystem::path &pdfDir) {
    for (int ib = 1; ib <= summary->GetNbinsX(); ++ib) {
        const double low = summary->GetXaxis()->GetBinLowEdge(ib), high = summary->GetXaxis()->GetBinUpEdge(ib);
        auto item = std::find_if(points.begin(), points.end(), [&](const auto &point) {
            return point.centralityLow == low && point.centralityHigh == high;
        });
        if (item == points.end()) throw std::runtime_error("Global constant local display lacks a nominal centrality group");
        const auto split = item->label.find("_pt_");
        if (split == std::string::npos) throw std::runtime_error("Cannot identify centrality directory from ratio label " + item->label);
        const std::string group = item->label.substr(0, split);
        auto *input = localInputs->GetDirectory(group.c_str());
        if (!input) throw std::runtime_error("Missing saved local ratio directory " + group);
        auto *original = dynamic_cast<TH1D *>(input->Get("h_matter_antimatter_ratio_stat"));
        auto *originalSys = dynamic_cast<TH1D *>(input->Get("h_matter_antimatter_ratio_sys"));
        auto *originalFit = dynamic_cast<TF1 *>(input->Get("f_matter_antimatter_ratio_pol0"));
        if (!original || !originalSys || !originalFit) throw std::runtime_error("Missing saved local ratio histogram/fit for " + group);
        auto ratio = std::unique_ptr<TH1D>(static_cast<TH1D *>(original->Clone())); ratio->SetDirectory(nullptr);
        auto sys = std::unique_ptr<TH1D>(static_cast<TH1D *>(originalSys->Clone())); sys->SetDirectory(nullptr);
        auto localFit = std::unique_ptr<TF1>(static_cast<TF1 *>(originalFit->Clone()));
        if (localFit->GetParameter(0) != summary->GetBinContent(ib) || localFit->GetParError(0) != summary->GetBinError(ib))
            throw std::runtime_error("Local pol0 display disagrees with immutable centrality summary: " + group);
        const double localSystematic = summarySys ? std::max(std::abs(summarySys->GetBinContent(ib)), std::abs(summarySys->GetBinError(ib))) : 0.;
        auto *destination = outDir->GetDirectory(group.c_str()); if (!destination) destination = outDir->mkdir(group.c_str());
        if (!destination) throw std::runtime_error("Cannot create local ratio display directory " + group);
        DrawRatioGlobalPol0LocalCanvas(ratio.get(), sys.get(), localFit.get(), localSystematic,
                                       fit, globalSystematic, group, labels, destination, pdfDir);
    }
}

void RunGlobalRatioPol0Summary(const std::vector<RatioGlobalPoint> &points,
                                const std::vector<RatioGlobalVariationMap> &selection,
                                const std::vector<RatioGlobalVariationMap> &absorption,
                                TH1D *localStat, TH1D *localSys, double gaussianMaxChi2Ndf,
                                double absorptionLength, const PlotLabelConfig &labels,
                                TDirectory *outDir, const std::filesystem::path &outputDirectory,
                                bool selectionEnabled = true, bool absorptionEnabled = true,
                                TDirectory *localInputs = nullptr) {
    const auto nominal = FitRatioGlobalPol0(points);
    if (!nominal.valid) throw std::runtime_error("Global shared-constant nominal ratio fit is unreliable");
    const auto selectionFits = FitRatioGlobalPol0Variations(points, selection);
    const auto absorptionFits = FitRatioGlobalPol0Variations(points, absorption);
    const auto count = [](const auto &rows) { return std::count_if(rows.begin(), rows.end(), [](const auto &row) { return row.accepted; }); };
    WriteRatioGlobalPol0InputAudit(points, selection, absorption, nominal, outDir, outputDirectory);
    WriteRatioGlobalPol0VariationAudit(selectionFits, absorptionFits, outDir, outputDirectory);
    if ((selectionEnabled && count(selectionFits) == 0) || (absorptionEnabled && count(absorptionFits) == 0))
        throw std::runtime_error("Global constant ratio has no complete reliable enabled-source variation; no zero substitution");
    const auto pdfDir = outputDirectory / "OutPlots"; std::filesystem::create_directories(pdfDir);
    auto *qaDirectory = outDir->GetDirectory("GlobalConstantQA");
    if (!qaDirectory) qaDirectory = outDir->mkdir("GlobalConstantQA");
    if (!qaDirectory) throw std::runtime_error("Cannot create global constant systematic QA directory");
    const auto qaPdfDir = pdfDir / "GlobalConstantQA"; std::filesystem::create_directories(qaPdfDir);
    const auto systematics = DrawRatioGlobalPol0Systematics(nominal, selectionFits, absorptionFits,
        gaussianMaxChi2Ndf, absorptionLength, selectionEnabled, absorptionEnabled, qaDirectory, qaPdfDir);
    TF1 function("f_matter_antimatter_ratio_global_pol0", "pol0", localStat->GetXaxis()->GetXmin(), localStat->GetXaxis()->GetXmax());
    function.SetFitResult(*nominal.fitResult); function.SetChisquare(nominal.chi2); function.SetNDF(nominal.ndf); function.SetNumberFitPoints(nominal.npoints);
    TMatrixDSym covariance(1); covariance(0, 0) = nominal.variance;
    GeneralHelper::Json audit = {{"model", "R(C,pT)=R0"}, {"objective", "sum over every raw split ratio point (ratio-R0)^2/nominal_stat_error^2"},
        {"bin_average", "constant R0; exactly the ROOT option I bin-average convention"}, {"npoints", nominal.npoints}, {"nparameters", 1},
        {"ndf", nominal.ndf}, {"R0", nominal.value}, {"stat_error", nominal.statError}, {"variance", nominal.variance},
        {"chi2", nominal.chi2}, {"status", nominal.status}, {"covariance_status", nominal.covarianceStatus},
        {"selection_sigma", systematics.selection}, {"absorption_sigma", systematics.absorption}, {"total_sigma", systematics.total},
        {"selection_keys_seen", selectionFits.size()}, {"selection_fits_accepted", count(selectionFits)},
        {"absorption_labels_seen", absorptionFits.size()}, {"absorption_fits_accepted", count(absorptionFits)},
        {"selection_systematics_enabled", selectionEnabled}, {"absorption_systematics_enabled", absorptionEnabled},
        {"gaussian_max_chi2_ndf", gaussianMaxChi2Ndf}, {"absorption_length", absorptionLength},
        {"systematics_method", "unchanged paired complete raw variations; nominal+-3stat Gaussian quality/RMS; label envelope; quadrature"},
        {"statistical_errors", "fixed nominal per-point errors, not chi2-rescaled"},
        {"pt_or_centrality_width_weights", false}, {"summary_points", "local pol0 values: display only, not global-fit inputs"},
        {"band_display", "separate horizontal statistical and systematic bands; no centrality dependence assumed"},
        {"observable_refit", true}, {"mass_fit", false}, {"training_or_wp", false}};
    outDir->cd(); function.Write(function.GetName(), TObject::kOverwrite);
    nominal.fitResult->Write("fit_result_matter_antimatter_ratio_global_pol0", TObject::kOverwrite);
    covariance.Write("cov_matter_antimatter_ratio_global_pol0", TObject::kOverwrite);
    TNamed metadata("h3l_ratio_global_pol0_metadata", audit.dump().c_str()); metadata.Write(metadata.GetName(), TObject::kOverwrite);
    std::ofstream json(outputDirectory / "global_pol0_audit.json"); json << audit.dump(2) << '\n';
    TH1D sources("h_matter_antimatter_ratio_global_pol0_syst_sources", ";Source;Absolute systematic uncertainty", 3, .5, 3.5);
    sources.SetDirectory(nullptr); sources.GetXaxis()->SetBinLabel(1, "Selection"); sources.GetXaxis()->SetBinLabel(2, "Absorption"); sources.GetXaxis()->SetBinLabel(3, "Total");
    sources.SetBinContent(1, systematics.selection); sources.SetBinContent(2, systematics.absorption); sources.SetBinContent(3, systematics.total);
    sources.Write(sources.GetName(), TObject::kOverwrite);
    DrawRatioGlobalPol0Publication(points, nominal, systematics, localStat, localSys, &function, labels, outDir, pdfDir);
    DrawRatioGlobalPol0LocalComparisons(points, nominal, systematics.total, localStat, localSys, labels,
                                         localInputs ? localInputs : outDir, outDir, pdfDir);
    std::cout << "[Info] Ratio global shared pol0: R0=" << nominal.value << ", stat=" << nominal.statError
              << ", selectionSys=" << systematics.selection << ", absorptionSys=" << systematics.absorption
              << ", totalSys=" << systematics.total << ", chi2=" << nominal.chi2 << ", ndf=" << nominal.ndf
              << ", npoints=" << nominal.npoints << ", completeSelection=" << count(selectionFits)
              << ", completeAbsorption=" << count(absorptionFits) << std::endl;
}

void RenderSavedRatioPresentation(const std::string &inputRoot, const std::string &outputRoot,
                                   const std::filesystem::path &outputDirectory, const PlotLabelConfig &labels,
                                   double gaussianMaxChi2Ndf, double absorptionLength,
                                   bool selectionEnabled = true, bool absorptionEnabled = true) {
    const auto inputPath = std::filesystem::canonical(inputRoot);
    if (std::filesystem::exists(outputRoot) || inputPath == std::filesystem::weakly_canonical(outputRoot))
        throw std::runtime_error("Ratio refresh requires a new output ROOT distinct from the immutable input");
    TFile input(inputRoot.c_str(), "READ"); if (input.IsZombie()) throw std::runtime_error("Cannot read saved ratio ROOT");
    auto *pointTree = dynamic_cast<TTree *>(input.Get("ratio_global_pol0_points"));
    const bool legacyRaw = !pointTree;
    if (!pointTree) pointTree = dynamic_cast<TTree *>(input.Get("ratio_global_pol1_points"));
    auto *rawTree = dynamic_cast<TTree *>(input.Get(legacyRaw ? "ratio_global_pol1_variation_points" : "ratio_global_pol0_variation_points"));
    if (!pointTree || !rawTree) throw std::runtime_error("Refresh requires raw per-point nominal and variation trees; compressed a/b are not sufficient");
    std::vector<RatioGlobalPoint> points;
    {
        TTreeReader reader(pointTree);
        TTreeReaderValue<std::string> label(reader, "label");
        TTreeReaderValue<double> low(reader, "centrality_low"), high(reader, "centrality_high"), ptLow(reader, "pt_low"), ptHigh(reader, "pt_high"), ratio(reader, "ratio"), error(reader, "stat_error");
        while (reader.Next()) points.push_back({*label, *low, *high, *ptLow, *ptHigh, *ratio, *error});
    }
    std::map<std::string, size_t> indices;
    for (size_t i = 0; i < points.size(); ++i)
        if (!indices.emplace(points[i].label, i).second) throw std::runtime_error("Duplicate saved ratio point label");
    std::vector<RatioGlobalVariationMap> selection(points.size()), absorption(points.size());
    {
        TTreeReader reader(rawTree);
        TTreeReaderValue<std::string> source(reader, "source"), key(reader, "variation_key"), label(reader, "label");
        TTreeReaderValue<double> ratio(reader, "ratio"), error(reader, "nominal_stat_error");
        while (reader.Next()) {
            auto index = indices.find(*label);
            if (index == indices.end() || *error != points[index->second].statError || (*source != "selection" && *source != "absorption"))
                throw std::runtime_error("Saved raw ratio variation has an unknown observation/source or changed statistical weight");
            auto &byPoint = *source == "selection" ? selection : absorption;
            if (!byPoint[index->second].emplace(*key, *ratio).second) throw std::runtime_error("Duplicate saved raw ratio variation key/point");
        }
    }
    auto *originalStat = dynamic_cast<TH1D *>(input.Get("h_matter_antimatter_ratio_vs_centrality"));
    auto *originalSys = dynamic_cast<TH1D *>(input.Get("h_matter_antimatter_ratio_vs_centrality_sys"));
    if (!originalStat || !originalSys) throw std::runtime_error("Missing saved local-pol0 summary histograms");
    auto localStat = std::unique_ptr<TH1D>(static_cast<TH1D *>(originalStat->Clone())); localStat->SetDirectory(nullptr);
    auto localSys = std::unique_ptr<TH1D>(static_cast<TH1D *>(originalSys->Clone())); localSys->SetDirectory(nullptr);
    std::filesystem::create_directories(outputDirectory);
    std::filesystem::create_directories(std::filesystem::path(outputRoot).parent_path());
    TFile output(outputRoot.c_str(), "CREATE"); if (output.IsZombie()) throw std::runtime_error("Cannot create new ratio refresh ROOT");
    RunGlobalRatioPol0Summary(points, selection, absorption, localStat.get(), localSys.get(), gaussianMaxChi2Ndf,
        absorptionLength, labels, &output, outputDirectory, selectionEnabled, absorptionEnabled, &input);
    output.cd();
    GeneralHelper::Json provenance = {{"input_root", inputPath.string()}, {"source_point_tree", pointTree->GetName()},
        {"source_variation_tree", rawTree->GetName()}, {"source_rows", rawTree->GetEntries()},
        {"observable_refit", true}, {"refit_model", "one shared constant R0 from all raw ratio points and complete raw variations"},
        {"invariant_mass_refit", false}, {"training_or_wp", false}, {"old_pol1_coefficients_used", false},
        {"local_pol0_values_and_errors", "read unchanged from saved TF1 and summary histograms"},
        {"old_physics_objects_written", false}, {"replaced_presentations", "main summary and eight local pT comparison canvases"}};
    TNamed metadata("h3l_ratio_constant_refresh_metadata", provenance.dump().c_str()); metadata.Write(metadata.GetName(), TObject::kOverwrite);
    std::ofstream json(outputDirectory / "ratio_constant_refresh_audit.json"); json << provenance.dump(2) << '\n';
    output.Close(); input.Close();
}

} // namespace
} // namespace UnifiedAnalysis
