#pragma once

#include "Dependencies.h"
#include "RatioGlobalConstantSummary.h"

namespace UnifiedAnalysis { namespace {

int RunMatterAntimatterRatioMode(const GeneralHelper::Json &cfg, const BinPlan &plan) {
    RatioChargeInputsFromConfig(cfg);
    std::cout << "[Info] bdt_spectrum antimatter/matter ratio mode enabled: build paired charge trials in memory." << std::endl;
    int ratioNToys = 500;
    if (cfg.contains("analysis") && cfg["analysis"].is_object()) {
        const auto &analysis = cfg["analysis"];
        if (analysis.contains("mode_profiles") && analysis["mode_profiles"].is_object() &&
            analysis["mode_profiles"].contains("bdt_spectrum") && analysis["mode_profiles"]["bdt_spectrum"].is_object()) {
            ratioNToys = GetI(analysis["mode_profiles"]["bdt_spectrum"], "ratio_ntrails", ratioNToys);
            ratioNToys = GetI(analysis["mode_profiles"]["bdt_spectrum"], "ratio_ntrials", ratioNToys);
        }
        if (analysis.contains("bdt_spectrum") && analysis["bdt_spectrum"].is_object()) {
            ratioNToys = GetI(analysis["bdt_spectrum"], "ratio_ntrails", ratioNToys);
            ratioNToys = GetI(analysis["bdt_spectrum"], "ratio_ntrials", ratioNToys);
        }
    }
    ratioNToys = std::max(10, ratioNToys);

    auto matterCfg = ConfigForMatterState(cfg, "matter", false);
    auto antimatterCfg = ConfigForMatterState(cfg, "antimatter", false);
    if (!matterCfg["analysis"].contains("systematics") || !matterCfg["analysis"]["systematics"].is_object()) {
        matterCfg["analysis"]["systematics"] = GeneralHelper::Json::object();
    }
    if (!antimatterCfg["analysis"].contains("systematics") || !antimatterCfg["analysis"]["systematics"].is_object()) {
        antimatterCfg["analysis"]["systematics"] = GeneralHelper::Json::object();
    }
    matterCfg["analysis"]["systematics"]["syst_ntrails"] = ratioNToys;
    antimatterCfg["analysis"]["systematics"]["syst_ntrails"] = ratioNToys;
    const BinPlan matterPlan = PlanForRatioMatterState(plan, cfg, matterCfg);
    const BinPlan antimatterPlan = PlanForRatioMatterState(plan, cfg, antimatterCfg);
    SpectrumRatioCapture matterCapture;
    SpectrumRatioCapture antimatterCapture;
    const int matterStatus = RunSpectrumMode(matterCfg, matterPlan, "bdt_spectrum", &matterCapture);
    const int antimatterStatus = RunSpectrumMode(antimatterCfg, antimatterPlan, "bdt_spectrum", &antimatterCapture);
    if (matterStatus != 0 || antimatterStatus != 0) return matterStatus != 0 ? matterStatus : antimatterStatus;

    const auto ratioCfg = BuildRunConfig(ConfigForMatterState(cfg, "both", false), "bdt_spectrum");
    const std::filesystem::path ratioOutDir =
        std::filesystem::path(ratioCfg.outputRoot).parent_path().parent_path() / "matter_antimatter_ratio";
    std::filesystem::create_directories(ratioOutDir);
    TFile fRatio((ratioOutDir / "matter_antimatter_ratio.root").string().c_str(), "RECREATE");
    if (fRatio.IsZombie()) {
        throw std::runtime_error("Cannot create antimatter/matter ratio output ROOT");
    }

    const auto groups = BuildGroups("bdt_spectrum", plan);
    std::vector<double> cenEdges = ratioCfg.cenBins;
    std::unique_ptr<TH1D> hRatioVsCent;
    std::unique_ptr<TH1D> hRatioVsCentSys;
    std::unique_ptr<TH1D> hLocalPol0Chi2Ndf;
    std::vector<RatioGlobalPoint> globalPoints;
    std::vector<RatioGlobalVariationMap> globalSelectionByPoint;
    std::vector<RatioGlobalVariationMap> globalAbsorptionByPoint;
    if (cenEdges.size() >= 2) {
        hRatioVsCent = std::make_unique<TH1D>("h_matter_antimatter_ratio_vs_centrality",
                                              ";Centrality (%);Antimatter / matter",
                                              static_cast<int>(cenEdges.size() - 1),
                                              cenEdges.data());
        hRatioVsCent->SetDirectory(nullptr);
        hRatioVsCent->SetStats(false);
        hRatioVsCentSys = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatioVsCent->Clone("h_matter_antimatter_ratio_vs_centrality_sys")));
        hRatioVsCentSys->SetDirectory(nullptr);
        hRatioVsCentSys->Reset("ICES");
        hLocalPol0Chi2Ndf = std::make_unique<TH1D>("h_matter_antimatter_ratio_local_pol0_chi2ndf_vs_centrality",
                                                   ";Centrality (%);Local pol0 #chi^{2}/ndf",
                                                   static_cast<int>(cenEdges.size() - 1), cenEdges.data());
        hLocalPol0Chi2Ndf->SetDirectory(nullptr);
        hLocalPol0Chi2Ndf->SetStats(false);
    }

    for (const auto &group : groups) {
        TDirectory *gdir = fRatio.mkdir(group.dirName.c_str());
        if (!gdir) continue;
        auto itMatter = matterCapture.groups.find(group.dirName);
        auto itAnti = antimatterCapture.groups.find(group.dirName);
        if (itMatter == matterCapture.groups.end() || itAnti == antimatterCapture.groups.end() ||
            !itMatter->second.hCorrected || !itAnti->second.hCorrected) {
            std::cerr << "[Warn] Ratio: missing in-memory charge capture for " << group.dirName << std::endl;
            continue;
        }
        const auto &matter = itMatter->second;
        const auto &antimatter = itAnti->second;
        auto hMatter = std::unique_ptr<TH1D>(static_cast<TH1D *>(matter.hCorrected->Clone("h_matter_spectrum_stat")));
        auto hAnti = std::unique_ptr<TH1D>(static_cast<TH1D *>(antimatter.hCorrected->Clone("h_antimatter_spectrum_stat")));
        hMatter->SetDirectory(nullptr);
        hAnti->SetDirectory(nullptr);
        auto hRatio = std::unique_ptr<TH1D>(static_cast<TH1D *>(hAnti->Clone("h_matter_antimatter_ratio_stat")));
        hRatio->SetDirectory(nullptr);
        hRatio->SetStats(false);
        hRatio->Divide(hMatter.get());
        auto hRatioSys = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatio->Clone("h_matter_antimatter_ratio_sys")));
        hRatioSys->Reset("ICES");
        hRatioSys->SetDirectory(nullptr);
        auto hRatioAbsSys = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatio->Clone("h_matter_antimatter_ratio_sys_absorption")));
        hRatioAbsSys->Reset("ICES");
        hRatioAbsSys->SetDirectory(nullptr);
        auto hRatioSelectionSys = std::unique_ptr<TH1D>(static_cast<TH1D *>(hRatio->Clone("h_matter_antimatter_ratio_sys_selection")));
        hRatioSelectionSys->Reset("ICES");
        hRatioSelectionSys->SetDirectory(nullptr);
        for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
            const double m = hMatter->GetBinContent(ib);
            const double a = hAnti->GetBinContent(ib);
            const double r = hRatio->GetBinContent(ib);
            if (m <= 0.0 || a <= 0.0 || r <= 0.0) continue;
            const double statRel2 = std::pow(hMatter->GetBinError(ib) / m, 2) +
                                    std::pow(hAnti->GetBinError(ib) / a, 2);
            hRatio->SetBinError(ib, r * std::sqrt(std::max(0.0, statRel2)));
        }
        const auto pairedByBin = DrawPairedRatioPerPtQA(hRatio.get(), hRatioSelectionSys.get(),
                                                        matter, antimatter,
                                                        ratioCfg.perPtBinGaussFitMaxChi2Ndf,
                                                        group.dirName, gdir, ratioOutDir / "OutPlots");
        if (static_cast<size_t>(hRatio->GetNbinsX()) != group.items.size() || pairedByBin.size() != group.items.size())
            throw std::runtime_error("Ratio global shared pol0: nominal/selection bin coverage differs from plan for " + group.dirName);
        if (matter.absorptionVariantLabels != antimatter.absorptionVariantLabels ||
            matter.absorptionVariants.size() != matter.absorptionVariantLabels.size() ||
            antimatter.absorptionVariants.size() != matter.absorptionVariantLabels.size())
            throw std::runtime_error("Ratio global shared pol0: charge absorption labels/variants differ for " + group.dirName);
        for (int ib = 1; ib <= hRatio->GetNbinsX(); ++ib) {
            const auto &item = group.items.at(static_cast<size_t>(ib - 1));
            globalPoints.push_back({item.label, item.cenMin, item.cenMax, item.ptMin, item.ptMax,
                                    hRatio->GetBinContent(ib), hRatio->GetBinError(ib)});
            globalSelectionByPoint.push_back(pairedByBin.at(static_cast<size_t>(ib - 1)));
            RatioGlobalVariationMap absorptionValues;
            for (size_t iv = 0; iv < matter.absorptionVariantLabels.size(); ++iv) {
                const auto &label = matter.absorptionVariantLabels[iv];
                const auto *m = matter.absorptionVariants[iv].get();
                const auto *a = antimatter.absorptionVariants[iv].get();
                if (label.empty() || absorptionValues.count(label) || !m || !a ||
                    m->GetNbinsX() != hRatio->GetNbinsX() || a->GetNbinsX() != hRatio->GetNbinsX())
                    throw std::runtime_error("Ratio global shared pol0: incomplete/duplicate absorption label " + label);
                const double mv = m->GetBinContent(ib), av = a->GetBinContent(ib);
                absorptionValues[label] = mv > 0.0 && av > 0.0 && std::isfinite(mv) && std::isfinite(av)
                    ? av / mv : std::numeric_limits<double>::quiet_NaN();
            }
            globalAbsorptionByPoint.push_back(std::move(absorptionValues));
        }
        auto pol0 = std::make_unique<TF1>(("f_matter_antimatter_ratio_pol0_" + SanitizeName(group.dirName)).c_str(), "pol0",
                                          hRatio->GetXaxis()->GetXmin(), hRatio->GetXaxis()->GetXmax());
        hRatio->Fit(pol0.get(), "QI0");
        const auto pol0AbsorptionResult = DrawRatioAbsorptionScanQA(hRatio.get(),
                                                                    hRatioAbsSys.get(),
                                                                    matter.absorptionVariants,
                                                                    antimatter.absorptionVariants,
                                                                    matter.absorptionVariantLabels,
                                                                    ratioCfg.absorptionLength,
                                                                    pol0.get(),
                                                                    group.dirName,
                                                                    gdir,
                                                                    ratioOutDir / "OutPlots");
        UpdateRatioTotalSysFromSources(hRatioSys.get(),
                                       hRatioSelectionSys.get(),
                                       hRatioAbsSys.get());
        const auto pol0SelectionResult = DrawPairedRatioPol0QA(hRatio.get(), pol0.get(), pairedByBin,
                                                               ratioCfg.integralGaussFitMaxChi2Ndf,
                                                               group.dirName, gdir, ratioOutDir / "OutPlots");
        const double pol0SelectionSys = pol0SelectionResult.sigma;
        const double pol0AbsSys = pol0AbsorptionResult.sigma;
        const double pol0TotalSys = std::hypot(pol0SelectionSys, pol0AbsSys);
        DrawRatioSystematicSourceOverview(hRatio.get(),
                                          hRatioSelectionSys.get(),
                                          hRatioAbsSys.get(),
                                          hRatioSys.get(),
                                          pol0.get(),
                                          pol0SelectionSys,
                                          pol0AbsSys,
                                          pol0TotalSys,
                                          group.dirName,
                                          gdir,
                                          ratioOutDir / "OutPlots");
        if (hRatioVsCent && !group.items.empty()) {
            const int ib = hRatioVsCent->FindBin(0.5 * (group.items.front().cenMin + group.items.front().cenMax));
            hRatioVsCent->SetBinContent(ib, pol0->GetParameter(0));
            hRatioVsCent->SetBinError(ib, pol0->GetParError(0));
            if (hLocalPol0Chi2Ndf) {
                const double chi2Ndf = pol0->GetNDF() > 0
                                           ? pol0->GetChisquare() / static_cast<double>(pol0->GetNDF())
                                           : 0.0;
                hLocalPol0Chi2Ndf->SetBinContent(ib, chi2Ndf);
            }
            if (hRatioVsCentSys) {
                hRatioVsCentSys->SetBinContent(ib, pol0TotalSys);
                hRatioVsCentSys->SetBinError(ib, pol0TotalSys);
            }
        }
        gdir->cd();
        WriteRatioChargeCapture(matter, "matter", gdir);
        WriteRatioChargeCapture(antimatter, "antimatter", gdir);
        gdir->cd();
        hMatter->Write("h_matter_spectrum_stat", TObject::kOverwrite);
        hAnti->Write("h_antimatter_spectrum_stat", TObject::kOverwrite);
        hMatter->Write("h_matter_corrected_counts", TObject::kOverwrite);
        hAnti->Write("h_antimatter_corrected_counts", TObject::kOverwrite);
        hRatio->Write("h_matter_antimatter_ratio_stat", TObject::kOverwrite);
        hRatioSys->Write("h_matter_antimatter_ratio_sys", TObject::kOverwrite);
        if (hRatioSelectionSys) hRatioSelectionSys->Write("h_matter_antimatter_ratio_sys_selection", TObject::kOverwrite);
        hRatioAbsSys->Write("h_matter_antimatter_ratio_sys_absorption", TObject::kOverwrite);
        pol0->Write("f_matter_antimatter_ratio_pol0", TObject::kOverwrite);
        // Local comparison canvases are drawn after the global constant is available.
    }
    if (!hRatioVsCent || globalPoints.size() != plan.items.size())
        throw std::runtime_error("Ratio global shared pol0: complete nominal plan is required; missing groups/bins cannot be skipped");
    fRatio.cd();
    hRatioVsCent->Write("h_matter_antimatter_ratio_vs_centrality", TObject::kOverwrite);
    if (hRatioVsCentSys) hRatioVsCentSys->Write("h_matter_antimatter_ratio_vs_centrality_sys", TObject::kOverwrite);
    if (hLocalPol0Chi2Ndf) {
        hLocalPol0Chi2Ndf->SetLineColor(kAzure + 2);
        hLocalPol0Chi2Ndf->SetLineWidth(2);
        hLocalPol0Chi2Ndf->SetMinimum(0.0);
        auto canvas = std::make_unique<TCanvas>("c_matter_antimatter_ratio_local_pol0_chi2ndf_vs_centrality",
                                                "Local pol0 chi2/NDF", 900, 700);
        canvas->SetLeftMargin(0.14); canvas->SetBottomMargin(0.12); canvas->SetTicks(1, 1);
        hLocalPol0Chi2Ndf->Draw("HIST");
        fRatio.cd();
        hLocalPol0Chi2Ndf->Write(hLocalPol0Chi2Ndf->GetName(), TObject::kOverwrite);
        canvas->Write(canvas->GetName(), TObject::kOverwrite);
        canvas->SaveAs((ratioOutDir / "OutPlots/c_matter_antimatter_ratio_local_pol0_chi2ndf_vs_centrality.pdf").string().c_str());
    }
    RunGlobalRatioPol0Summary(globalPoints, globalSelectionByPoint, globalAbsorptionByPoint,
                             hRatioVsCent.get(), hRatioVsCentSys.get(), ratioCfg.integralGaussFitMaxChi2Ndf,
                             ratioCfg.absorptionLength, ratioCfg.plotLabels, &fRatio, ratioOutDir,
                             ratioCfg.doSystematics, ratioCfg.doSystematics && IsAbsorptionCorrectionEnabled(ratioCfg) && !ratioCfg.systAbsorptionFiles.empty());
    fRatio.Close();
    std::cout << "[Info] Antimatter/matter ratio output: " << (ratioOutDir / "matter_antimatter_ratio.root") << std::endl;
    return 0;
}

} // namespace
} // namespace UnifiedAnalysis
