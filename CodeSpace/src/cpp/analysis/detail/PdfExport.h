#pragma once

#include "Dependencies.h"
#include "RunConfiguration.h"

namespace UnifiedAnalysis { namespace {

std::string BuildPdfNameWithSuffix(const std::string &baseName,
                                   const std::string &relPath,
                                   std::unordered_map<std::string, int> &usedNames) {
    auto sanitize = [](std::string s) {
        for (char &c : s) {
            if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_') c = '_';
        }
        return s;
    };

    const std::string stem = sanitize(baseName);
    const bool hasBinInfoInName =
        (stem.find("cen_") != std::string::npos) ||
        (stem.find("_pt_") != std::string::npos) ||
        (stem.find("_rad_") != std::string::npos) ||
        (stem.find("_ct_") != std::string::npos);

    std::string candidate = stem;
    if (!hasBinInfoInName) {
        std::string relTag = relPath;
        std::replace(relTag.begin(), relTag.end(), '/', '_');
        relTag = sanitize(relTag);
        if (!relTag.empty()) {
            candidate += "_" + relTag;
        }
    }

    auto it = usedNames.find(candidate);
    if (it == usedNames.end()) {
        usedNames[candidate] = 1;
        return candidate;
    }

    int idx = ++it->second;
    std::string candidateIndexed = candidate + "_" + std::to_string(idx);
    while (usedNames.count(candidateIndexed)) {
        ++idx;
        candidateIndexed = candidate + "_" + std::to_string(idx);
    }
    usedNames[candidateIndexed] = 1;
    return candidateIndexed;
}

void ExportRootObjectsToPdf(TDirectory *dir,
                            const std::filesystem::path &outRoot,
                            const std::string &relPath,
                            bool inStdDir,
                            std::unordered_map<std::string, int> &usedNames) {
    if (!dir) return;
    TIter next(dir->GetListOfKeys());
    while (auto *key = dynamic_cast<TKey *>(next())) {
        if (!key) continue;
        TObject *obj = key->ReadObj();
        if (!obj) continue;

        if (obj->InheritsFrom(TDirectory::Class())) {
            const std::string nextRel = relPath.empty() ? obj->GetName() : (relPath + "/" + obj->GetName());
            const bool nextInStd = inStdDir || (std::string(obj->GetName()) == "std");
            ExportRootObjectsToPdf(dynamic_cast<TDirectory *>(obj), outRoot, nextRel, nextInStd, usedNames);
            continue;
        }

        if (obj->InheritsFrom(TCanvas::Class())) {
            auto *c = dynamic_cast<TCanvas *>(obj);
            if (!c) continue;
            const std::string outName = BuildPdfNameWithSuffix(c->GetName(), relPath, usedNames);
            const std::filesystem::path outFile = outRoot / (outName + ".pdf");
            if (std::string(c->GetName()).rfind("c_merged_centrality_spectra", 0) == 0)
                SaveMergedCentralitySpectrumPdf(c, outFile.string());
            else
                c->SaveAs(outFile.string().c_str());
            continue;
        }

        if (inStdDir && obj->InheritsFrom(TH1::Class())) {
            auto *h = dynamic_cast<TH1 *>(obj);
            if (!h) continue;
            const std::string hname = h->GetName();
            if (hname.rfind("h_raw_over_nevents", 0) == 0) {
                std::string cname = hname;
                cname[0] = 'c';
                TObject *cObj = dir->Get(cname.c_str());
                auto *cFromDir = dynamic_cast<TCanvas *>(cObj);
                if (cFromDir) {
                    const std::string outName = BuildPdfNameWithSuffix(hname, relPath, usedNames);
                    const std::filesystem::path outFile = outRoot / (outName + ".pdf");
                    cFromDir->SaveAs(outFile.string().c_str());
                    continue;
                }
            }
            TCanvas cTmp((std::string("c_pdf_") + h->GetName()).c_str(), h->GetName(), 900, 700);
            cTmp.cd();
            if (h->InheritsFrom(TH2::Class())) h->Draw("COLZ");
            else h->Draw("E1");
            const std::string outName = BuildPdfNameWithSuffix(h->GetName(), relPath, usedNames);
            const std::filesystem::path outFile = outRoot / (outName + ".pdf");
            cTmp.SaveAs(outFile.string().c_str());
        }
    }
}

void SaveResultsToPdfIfRequested(const RunConfig &runCfg) {
    if (!runCfg.saveResultsToPdf) return;
    const std::filesystem::path outputDir = std::filesystem::path(runCfg.outputRoot).parent_path();
    const std::filesystem::path outPlotsDir = outputDir / "OutPlots";
    std::filesystem::create_directories(outPlotsDir);

    TFile fin(runCfg.outputRoot.c_str(), "READ");
    if (fin.IsZombie()) {
        std::cerr << "[save_results_to_pdf] cannot open ROOT output: " << runCfg.outputRoot << std::endl;
        return;
    }
    std::unordered_map<std::string, int> usedNames;
    ExportRootObjectsToPdf(&fin, outPlotsDir, "", false, usedNames);
    fin.Close();
}

} // namespace
} // namespace UnifiedAnalysis
