#pragma once

#include "RatioPresentation.h"
#include "h3l/fitting/RatioGlobalFit.h"
#include <TMatrixDSym.h>
#include <TNamed.h>

namespace UnifiedAnalysis { namespace {

struct RatioGlobalVariationFit {
    std::string key;
    std::string reason;
    int availablePoints{0};
    bool accepted{false};
    RatioGlobalPol1Result fit;
};

std::vector<RatioGlobalVariationFit> FitRatioGlobalVariations(
    const std::vector<RatioGlobalPoint> &points,
    const std::vector<RatioGlobalVariationMap> &byPoint) {
    if (byPoint.size() != points.size())
        throw std::runtime_error("Ratio global pol1: variation coverage differs from nominal point plan");
    const auto coherent = CoherentRatioVariationKeys(byPoint);
    const std::set<std::string> completeKeys(coherent.begin(), coherent.end());
    std::set<std::string> allKeys;
    for (const auto &point : byPoint)
        for (const auto &entry : point) allKeys.insert(entry.first);
    std::vector<RatioGlobalVariationFit> result;
    for (const auto &key : allKeys) {
        RatioGlobalVariationFit row;
        row.key = key;
        for (const auto &point : byPoint) {
            const auto value = point.find(key);
            if (value != point.end() && std::isfinite(value->second) && value->second > 0.0)
                ++row.availablePoints;
        }
        if (!completeKeys.count(key)) row.reason = "incomplete_or_invalid_point";
        else {
            row.fit = FitRatioGlobalPol1(points, RatioVariationValues(byPoint, key));
            row.accepted = row.fit.valid;
            row.reason = row.accepted ? "accepted" : "unreliable_global_fit";
        }
        result.push_back(std::move(row));
    }
    return result;
}

std::string RatioGlobalCsvField(const std::string &value) {
    std::string escaped = "\"";
    for (const char ch : value) { if (ch == '"') escaped += '"'; escaped += ch; }
    return escaped + "\"";
}

void WriteRatioGlobalPointAudit(const std::vector<RatioGlobalPoint> &points,
                                const RatioGlobalPol1Result &fit,
                                const std::vector<RatioGlobalVariationMap> &selection,
                                const std::vector<RatioGlobalVariationMap> &absorption,
                                TDirectory *outDir,
                                const std::filesystem::path &outputDir) {
    outDir->cd();
    TTree tree("ratio_global_pol1_points", "All nominal (centrality,pT) ratio observations; no centrality compression");
    tree.SetDirectory(nullptr);
    std::string label;
    double centralityLow, centralityHigh, ptLow, ptHigh, ratio, statError, prediction, pull, chi2Contribution;
    tree.Branch("label", &label);
    tree.Branch("centrality_low", &centralityLow);
    tree.Branch("centrality_high", &centralityHigh);
    tree.Branch("pt_low", &ptLow);
    tree.Branch("pt_high", &ptHigh);
    tree.Branch("ratio", &ratio);
    tree.Branch("stat_error", &statError);
    tree.Branch("bin_average_prediction", &prediction);
    tree.Branch("pull", &pull);
    tree.Branch("chi2_contribution", &chi2Contribution);
    std::ofstream csv(outputDir / "global_pol1_points.csv");
    csv << std::setprecision(17) << "label,centrality_low,centrality_high,pt_low,pt_high,ratio,stat_error,bin_average_prediction,pull,chi2_contribution\n";
    for (const auto &point : points) {
        label = point.label;
        centralityLow = point.centralityLow; centralityHigh = point.centralityHigh;
        ptLow = point.ptLow; ptHigh = point.ptHigh; ratio = point.ratio; statError = point.statError;
        prediction = RatioGlobalBinAverage(point, fit.parameters.data());
        pull = (ratio - prediction) / statError;
        chi2Contribution = pull * pull;
        tree.Fill();
        csv << RatioGlobalCsvField(label) << ',' << centralityLow << ',' << centralityHigh << ',' << ptLow << ',' << ptHigh
            << ',' << ratio << ',' << statError << ',' << prediction << ',' << pull << ',' << chi2Contribution << '\n';
    }
    tree.Write(tree.GetName(), TObject::kOverwrite);
    TTree variants("ratio_global_pol1_variation_points", "Accepted paired selection or absorption inputs before global refitting");
    variants.SetDirectory(nullptr);
    std::string source, key;
    variants.Branch("source", &source);
    variants.Branch("variation_key", &key);
    variants.Branch("label", &label);
    variants.Branch("ratio", &ratio);
    variants.Branch("nominal_stat_error", &statError);
    for (int is = 0; is < 2; ++is) {
        source = is == 0 ? "selection" : "absorption";
        const auto &maps = is == 0 ? selection : absorption;
        for (size_t ip = 0; ip < points.size(); ++ip) {
            label = points[ip].label;
            statError = points[ip].statError;
            for (const auto &entry : maps.at(ip)) {
                key = entry.first; ratio = entry.second;
                variants.Fill();
            }
        }
    }
    variants.Write(variants.GetName(), TObject::kOverwrite);
}

void WriteRatioGlobalVariationAudit(const std::vector<RatioGlobalVariationFit> &selection,
                                    const std::vector<RatioGlobalVariationFit> &absorption,
                                    TDirectory *outDir,
                                    const std::filesystem::path &outputDir) {
    outDir->cd();
    TTree tree("ratio_global_pol1_variation_fits", "Complete-point global pol1 refits and explicit incomplete-key rejections");
    tree.SetDirectory(nullptr);
    std::string source, key, reason;
    bool accepted;
    int availablePoints, npoints, ndf, status, covarianceStatus;
    double a, b, aStat, bStat, covAB, chi2;
    tree.Branch("source", &source); tree.Branch("variation_key", &key); tree.Branch("reason", &reason);
    tree.Branch("accepted", &accepted); tree.Branch("available_points", &availablePoints);
    tree.Branch("npoints", &npoints); tree.Branch("ndf", &ndf); tree.Branch("status", &status);
    tree.Branch("covariance_status", &covarianceStatus);
    tree.Branch("a", &a); tree.Branch("b", &b); tree.Branch("a_stat", &aStat); tree.Branch("b_stat", &bStat);
    tree.Branch("cov_ab", &covAB); tree.Branch("chi2", &chi2);
    std::ofstream csv(outputDir / "global_pol1_variation_fits.csv");
    csv << std::setprecision(17) << "source,variation_key,reason,accepted,available_points,npoints,ndf,status,covariance_status,a,b,a_stat,b_stat,cov_ab,chi2\n";
    for (int is = 0; is < 2; ++is) {
        source = is == 0 ? "selection" : "absorption";
        const auto &rows = is == 0 ? selection : absorption;
        for (const auto &row : rows) {
            key = row.key; reason = row.reason; accepted = row.accepted; availablePoints = row.availablePoints;
            npoints = row.fit.npoints; ndf = row.fit.fitResult ? row.fit.ndf : -1;
            status = row.fit.status; covarianceStatus = row.fit.covarianceStatus;
            a = b = aStat = bStat = covAB = chi2 = std::numeric_limits<double>::quiet_NaN();
            if (row.fit.fitResult) {
                a = row.fit.parameters[0]; b = row.fit.parameters[1];
                aStat = std::sqrt(row.fit.covariance[0]); bStat = std::sqrt(row.fit.covariance[3]);
                covAB = row.fit.covariance[1]; chi2 = row.fit.chi2;
            }
            tree.Fill();
            csv << RatioGlobalCsvField(source) << ',' << RatioGlobalCsvField(key) << ',' << RatioGlobalCsvField(reason)
                << ',' << accepted << ',' << availablePoints << ',' << npoints << ',' << ndf << ',' << status << ',' << covarianceStatus
                << ',' << a << ',' << b << ',' << aStat << ',' << bStat << ',' << covAB << ',' << chi2 << '\n';
        }
    }
    tree.Write(tree.GetName(), TObject::kOverwrite);
}

std::array<double, 2> DrawRatioGlobalSelectionSystematics(
    const std::vector<RatioGlobalVariationFit> &rows, const RatioGlobalPol1Result &nominal,
    double maxChi2Ndf, TDirectory *outDir, const std::filesystem::path &pdfDir) {
    std::array<double, 2> sigma{{0.0, 0.0}};
    for (int ip = 0; ip < 2; ++ip) {
        std::vector<double> values;
        for (const auto &row : rows) if (row.accepted) values.push_back(row.fit.parameters[ip]);
        const std::string parameter = ip == 0 ? "a" : "b";
        const double stat = std::sqrt(nominal.covariance[3 * ip]);
        auto hist = MakeValueDistribution("h_matter_antimatter_ratio_global_pol1_" + parameter + "_trails",
                                          "Global pol1 " + parameter, values, nominal.parameters[ip], stat, true);
        sigma[ip] = DrawGaussianToyDistribution(hist.get(), nominal.parameters[ip], stat, maxChi2Ndf,
                    "c_matter_antimatter_ratio_global_pol1_" + parameter + "_trails",
                    "Global pol1 " + parameter, "Coherent selection trials: all (centrality, pT) points",
                    outDir, pdfDir, true);
    }
    return sigma;
}

std::array<double, 2> DrawRatioGlobalAbsorptionSystematics(
    const std::vector<RatioGlobalVariationFit> &rows, const RatioGlobalPol1Result &nominal,
    double absorptionLength, TDirectory *outDir, const std::filesystem::path &pdfDir) {
    std::array<double, 2> sigma{{0.0, 0.0}};
    const int nAccepted = static_cast<int>(std::count_if(rows.begin(), rows.end(), [](const auto &row) { return row.accepted; }));
    for (int ip = 0; ip < 2; ++ip) {
        const std::string parameter = ip == 0 ? "a" : "b";
        const std::string name = "h_matter_antimatter_ratio_global_pol1_" + parameter + "_absorption_scan";
        auto hist = std::make_unique<TH1D>(name.c_str(), (";Absorption cross-section assumption;Global pol1 " + parameter).c_str(),
                                          nAccepted, 0.5, nAccepted + 0.5);
        hist->SetDirectory(nullptr); hist->SetStats(false);
        double low = std::numeric_limits<double>::infinity(), high = -low;
        int ib = 0;
        for (const auto &row : rows) {
            if (!row.accepted) continue;
            const double value = row.fit.parameters[ip];
            hist->SetBinContent(++ib, value); hist->GetXaxis()->SetBinLabel(ib, row.key.c_str());
            low = std::min(low, value); high = std::max(high, value);
        }
        const double length = absorptionLength > 0.0 ? absorptionLength : 0.5;
        sigma[ip] = length * (high - low);
        const double stat = std::sqrt(nominal.covariance[3 * ip]);
        low = std::min(low, nominal.parameters[ip] - stat); high = std::max(high, nominal.parameters[ip] + stat);
        const double pad = 0.25 * std::max(high - low, stat);
        hist->SetMinimum(low - pad); hist->SetMaximum(high + pad);
        hist->SetLineColor(kAzure + 2); hist->SetLineWidth(2); hist->SetMarkerStyle(20);
        const std::string canvasName = "c_matter_antimatter_ratio_global_pol1_" + parameter + "_absorption_scan";
        auto canvas = std::make_unique<TCanvas>(canvasName.c_str(), canvasName.c_str(), 900, 700);
        canvas->SetLeftMargin(0.14); canvas->SetBottomMargin(0.16);
        hist->Draw("HIST P");
        TLine line(0.5, nominal.parameters[ip], nAccepted + 0.5, nominal.parameters[ip]);
        line.SetLineStyle(2); line.Draw("SAME");
        TLatex text; text.SetNDC(); text.SetTextSize(0.035);
        text.DrawLatex(0.18, 0.86, ("Global joint pol1: " + parameter).c_str());
        text.DrawLatex(0.18, 0.81, Form("Absorption syst. = %.4g (#times %.2g envelope)", sigma[ip], length));
        outDir->cd(); hist->Write(hist->GetName(), TObject::kOverwrite);
        canvas->Write(canvasName.c_str(), TObject::kOverwrite);
        canvas->SaveAs((pdfDir / (canvasName + ".pdf")).string().c_str());
    }
    return sigma;
}

void DrawRatioGlobalPol1Publication(const std::vector<RatioGlobalPoint> &points,
                                    const RatioGlobalPol1Result &fit,
                                    TH1D *localStat, TH1D *localSys, TF1 *function,
                                    const std::array<double, 2> &totalSys,
                                    const PlotLabelConfig &labels, TDirectory *outDir,
                                    const std::filesystem::path &pdfDir) {
    const double xMin = localStat->GetXaxis()->GetXmin(), xMax = localStat->GetXaxis()->GetXmax();
    TGraphErrors allPoints;
    allPoints.SetName("g_matter_antimatter_ratio_global_pol1_all_points");
    double yLow = 1.0, yHigh = 1.0;
    for (const auto &point : points) {
        const int index = allPoints.GetN();
        allPoints.SetPoint(index, 0.5 * (point.centralityLow + point.centralityHigh), point.ratio);
        allPoints.SetPointError(index, 0.0, point.statError);
        yLow = std::min(yLow, point.ratio - point.statError); yHigh = std::max(yHigh, point.ratio + point.statError);
    }
    allPoints.SetMarkerStyle(24); allPoints.SetMarkerSize(0.8); allPoints.SetMarkerColor(kGray + 2); allPoints.SetLineColor(kGray + 2);
    TGraphErrors summaries;
    summaries.SetName("g_matter_antimatter_ratio_vs_centrality_stat");
    summaries.SetMarkerStyle(20); summaries.SetMarkerSize(1.1); summaries.SetLineWidth(2);
    std::vector<std::unique_ptr<TBox>> systematicBoxes;
    for (int ib = 1; ib <= localStat->GetNbinsX(); ++ib) {
        const double y = localStat->GetBinContent(ib), stat = localStat->GetBinError(ib);
        const int index = summaries.GetN();
        summaries.SetPoint(index, localStat->GetBinCenter(ib), y); summaries.SetPointError(index, 0.0, stat);
        const double syst = localSys ? std::max(std::abs(localSys->GetBinContent(ib)), std::abs(localSys->GetBinError(ib))) : 0.0;
        yLow = std::min(yLow, y - std::hypot(stat, syst)); yHigh = std::max(yHigh, y + std::hypot(stat, syst));
        if (syst > 0.0) {
            const double halfWidth = .11 * localStat->GetBinWidth(ib), x = localStat->GetBinCenter(ib);
            auto box = std::make_unique<TBox>(x - halfWidth, y - syst, x + halfWidth, y + syst);
            box->SetFillColorAlpha(kGray + 1, .28); box->SetLineColor(kGray + 1); systematicBoxes.push_back(std::move(box));
        }
    }
    TGraphErrors band;
    band.SetName("g_matter_antimatter_ratio_global_pol1_stat_band");
    // Built-in color survives ROOT-file reopening without a transient TColor registry.
    band.SetFillStyle(1001); band.SetFillColor(kAzure - 9); band.SetLineColor(kAzure - 9);
    for (int i = 0; i <= 180; ++i) {
        const double x = xMin + (xMax - xMin) * i / 180.;
        band.SetPoint(i, x, fit.Evaluate(x)); band.SetPointError(i, 0., fit.StatError(x));
        yLow = std::min(yLow, fit.Evaluate(x) - fit.StatError(x)); yHigh = std::max(yHigh, fit.Evaluate(x) + fit.StatError(x));
    }
    const double span = std::max(.12, yHigh - yLow);
    auto canvas = std::make_unique<TCanvas>("c_matter_antimatter_ratio_vs_centrality", "Global joint pol1", 1050, 850);
    canvas->SetLeftMargin(.13); canvas->SetRightMargin(.035); canvas->SetBottomMargin(.13); canvas->SetTopMargin(.045); canvas->SetTicks(1, 1);
    TH1D frame("h_matter_antimatter_ratio_global_pol1_frame", ";Centrality (%);Antimatter / matter", 90, xMin, xMax);
    frame.SetDirectory(nullptr); frame.SetStats(false); frame.SetMinimum(std::max(0., yLow - .42 * span)); frame.SetMaximum(yHigh + .55 * span);
    frame.GetXaxis()->SetTitleSize(.045); frame.GetYaxis()->SetTitleSize(.044); frame.Draw("AXIS");
    TLine unity(xMin, 1., xMax, 1.); unity.SetLineStyle(7); unity.SetLineColor(kGray + 2); unity.Draw("SAME");
    band.Draw("3 SAME");
    for (auto &box : systematicBoxes) box->Draw("SAME");
    allPoints.Draw("PZ SAME"); summaries.Draw("PZ SAME");
    function->SetLineColor(kAzure + 2); function->SetLineWidth(3); function->Draw("SAME"); frame.Draw("AXIS SAME");
    TLatex text; text.SetNDC(); text.SetTextSize(.036);
    text.DrawLatex(.16, .91, "#bf{ALICE} Work in Progress");
    const std::string collision = labels.collisionSystem + (labels.collisionEnergy.empty() ? "" : ", " + labels.collisionEnergy);
    text.SetTextSize(.030); text.DrawLatex(.16, .865, collision.c_str());
    const bool mergedRun3 = labels.period.find("LHC23") != std::string::npos &&
                            labels.period.find("LHC24") != std::string::npos && labels.period.find("LHC25") != std::string::npos;
    text.DrawLatex(.16, .825, mergedRun3 ? "LHC23 + LHC24 + LHC25" : labels.period.c_str());
    TLegend legend(.54, .765, .94, .925); legend.SetBorderSize(0); legend.SetFillStyle(0); legend.SetTextSize(.027);
    legend.AddEntry(&allPoints, "All (centrality, p_{T}) points (stat.)", "lep");
    legend.AddEntry(&summaries, "Local pol0 summaries (stat.)", "lep");
    if (!systematicBoxes.empty()) legend.AddEntry(systematicBoxes.front().get(), "Local summary syst.", "f");
    legend.AddEntry(function, "Joint pol1 fit to all points", "l"); legend.AddEntry(&band, "Fit stat. covariance band", "f"); legend.Draw();
    TPaveText box(.16, .145, .77, .315, "NDC"); box.SetFillStyle(0); box.SetBorderSize(0); box.SetTextAlign(12); box.SetTextSize(.029);
    box.AddText("R(C) = a + b C");
    box.AddText(Form("a = %.4g #pm %.3g (stat.) #pm %.3g (syst.)", fit.parameters[0], std::sqrt(fit.covariance[0]), totalSys[0]));
    box.AddText(Form("b = %.4g #pm %.3g (stat.) #pm %.3g (syst.) / %%", fit.parameters[1], std::sqrt(fit.covariance[3]), totalSys[1]));
    box.AddText(Form("#chi^{2}/NDF = %.3g/%d, p = %.3g; N = %d", fit.chi2, fit.ndf, fit.fitResult->Prob(), fit.npoints)); box.Draw();
    outDir->cd(); allPoints.Write(allPoints.GetName(), TObject::kOverwrite); summaries.Write(summaries.GetName(), TObject::kOverwrite);
    band.Write(band.GetName(), TObject::kOverwrite); canvas->Write(canvas->GetName(), TObject::kOverwrite);
    canvas->SaveAs((pdfDir / (std::string(canvas->GetName()) + ".pdf")).string().c_str());
}

void RunGlobalRatioPol1Summary(const std::vector<RatioGlobalPoint> &points,
                               const std::vector<RatioGlobalVariationMap> &selection,
                               const std::vector<RatioGlobalVariationMap> &absorption,
                               TH1D *localStat, TH1D *localSys, double gaussianMaxChi2Ndf,
                               double absorptionLength, const PlotLabelConfig &labels,
                               TDirectory *outDir, const std::filesystem::path &outputDir,
                               bool selectionEnabled = true, bool absorptionEnabled = true) {
    const auto nominal = FitRatioGlobalPol1(points);
    if (!nominal.valid) throw std::runtime_error("Ratio global pol1 nominal fit is unreliable");
    const auto selectionFits = FitRatioGlobalVariations(points, selection);
    const auto absorptionFits = FitRatioGlobalVariations(points, absorption);
    const auto acceptedCount = [](const auto &rows) { return std::count_if(rows.begin(), rows.end(), [](const auto &row) { return row.accepted; }); };
    outDir->cd();
    WriteRatioGlobalPointAudit(points, nominal, selection, absorption, outDir, outputDir);
    WriteRatioGlobalVariationAudit(selectionFits, absorptionFits, outDir, outputDir);
    if ((selectionEnabled && acceptedCount(selectionFits) == 0) ||
        (absorptionEnabled && acceptedCount(absorptionFits) == 0)) {
        const std::string reason = "Ratio global pol1 requires at least one complete accepted selection toy and absorption label; no zero uncertainty substitution";
        TNamed failure("h3l_ratio_global_pol1_failure", reason.c_str()); failure.Write(failure.GetName(), TObject::kOverwrite);
        throw std::runtime_error(reason);
    }
    const auto pdfDir = outputDir / "OutPlots"; std::filesystem::create_directories(pdfDir);
    const auto selectionSigma = selectionEnabled
        ? DrawRatioGlobalSelectionSystematics(selectionFits, nominal, gaussianMaxChi2Ndf, outDir, pdfDir)
        : std::array<double, 2>{{0.0, 0.0}};
    const auto absorptionSigma = absorptionEnabled
        ? DrawRatioGlobalAbsorptionSystematics(absorptionFits, nominal, absorptionLength, outDir, pdfDir)
        : std::array<double, 2>{{0.0, 0.0}};
    const std::array<double, 2> totalSigma{{std::hypot(selectionSigma[0], absorptionSigma[0]), std::hypot(selectionSigma[1], absorptionSigma[1])}};
    TF1 function("f_matter_antimatter_ratio_global_pol1", "pol1", localStat->GetXaxis()->GetXmin(), localStat->GetXaxis()->GetXmax());
    function.SetFitResult(*nominal.fitResult); function.SetChisquare(nominal.chi2); function.SetNDF(nominal.ndf); function.SetNumberFitPoints(nominal.npoints);
    TMatrixDSym covariance(2);
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) covariance(i, j) = nominal.covariance[2 * i + j];
    GeneralHelper::Json audit = {{"model", "R(C)=a+b*C"}, {"objective", "sum over all (centrality,pT) points of (ratio - bin-averaged pol1)^2 / nominal_stat_error^2"},
        {"bin_average", "integral over centrality bin divided by its width; for pol1 a+b*(C_low+C_high)/2"},
        {"pt_width_weighting", false}, {"npoints", nominal.npoints}, {"nparameters", 2}, {"ndf", nominal.ndf},
        {"chi2", nominal.chi2}, {"status", nominal.status}, {"covariance_status", nominal.covarianceStatus},
        {"parameters", nominal.parameters}, {"covariance", nominal.covariance},
        {"selection_systematics_enabled", selectionEnabled}, {"absorption_systematics_enabled", absorptionEnabled},
        {"selection_sigma", selectionSigma}, {"absorption_sigma", absorptionSigma}, {"total_sigma", totalSigma},
        {"selection_keys_seen", selectionFits.size()}, {"selection_fits_accepted", acceptedCount(selectionFits)},
        {"absorption_labels_seen", absorptionFits.size()}, {"absorption_fits_accepted", acceptedCount(absorptionFits)},
        {"variation_error_policy", "fixed nominal per-point statistical errors; no missing-point substitution"},
        {"selection_estimator", "same nominal+-3stat Gaussian quality guard / in-window RMS; signed unconstrained coefficient domains; observed ratios remain positive"},
        {"absorption_estimator", "configured length times max-minus-min for each fitted parameter"},
        {"systematic_combination", "quadrature per parameter; no unmeasured systematic covariance assumed"},
        {"local_pol0_summary_role", "display only; not input to global fit"}};
    outDir->cd();
    function.Write(function.GetName(), TObject::kOverwrite);
    nominal.fitResult->Write("fit_result_matter_antimatter_ratio_global_pol1", TObject::kOverwrite);
    covariance.Write("cov_matter_antimatter_ratio_global_pol1", TObject::kOverwrite);
    TNamed metadata("h3l_ratio_global_pol1_metadata", audit.dump().c_str()); metadata.Write(metadata.GetName(), TObject::kOverwrite);
    std::ofstream json(outputDir / "global_pol1_audit.json"); json << audit.dump(2) << '\n';
    TH2D sources("h_matter_antimatter_ratio_global_pol1_syst_sources", ";Parameter;Systematic source", 2, .5, 2.5, 3, .5, 3.5);
    sources.SetDirectory(nullptr); sources.GetXaxis()->SetBinLabel(1, "a"); sources.GetXaxis()->SetBinLabel(2, "b");
    sources.GetYaxis()->SetBinLabel(1, "Selection"); sources.GetYaxis()->SetBinLabel(2, "Absorption"); sources.GetYaxis()->SetBinLabel(3, "Total");
    for (int ip = 0; ip < 2; ++ip) { sources.SetBinContent(ip + 1, 1, selectionSigma[ip]); sources.SetBinContent(ip + 1, 2, absorptionSigma[ip]); sources.SetBinContent(ip + 1, 3, totalSigma[ip]); }
    sources.Write(sources.GetName(), TObject::kOverwrite);
    DrawRatioGlobalPol1Publication(points, nominal, localStat, localSys, &function, totalSigma, labels, outDir, pdfDir);
    std::cout << "[Info] Ratio global joint pol1: a=" << nominal.parameters[0] << ", b=" << nominal.parameters[1]
              << ", chi2=" << nominal.chi2 << ", ndf=" << nominal.ndf << ", npoints=" << nominal.npoints
              << ", coherentSelection=" << acceptedCount(selectionFits) << ", coherentAbsorption=" << acceptedCount(absorptionFits) << std::endl;
}

} // namespace
} // namespace UnifiedAnalysis
