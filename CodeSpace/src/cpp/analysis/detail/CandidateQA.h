#pragma once

#include "Dependencies.h"
#include "ObjectNames.h"

namespace UnifiedAnalysis { namespace {

void WriteOnTheFlyChecksOutput(const std::string &rootFilePath,
                               const std::vector<std::string> &qaColumns,
                               const std::vector<ProcessOneBinResult::H3lQAVars> &qaCandidates,
                               const std::vector<std::string> &variables,
                               const std::vector<Hist2DPair> &pairs,
                               const std::unordered_map<std::string, AxisSpec> &axisPool,
                               bool savePdf,
                               const std::string &pdfBaseDir) {
    if (qaColumns.empty()) return;

    const std::filesystem::path baseDir = std::filesystem::path(rootFilePath).parent_path();
    std::filesystem::path pdfDir;
    if (savePdf) {
        std::error_code ec;
        std::filesystem::remove_all(std::filesystem::path(pdfBaseDir), ec);
        pdfDir = std::filesystem::path(pdfBaseDir);
    }

    std::filesystem::create_directories(baseDir);
    if (savePdf) std::filesystem::create_directories(pdfDir);

    TFile checksFile(rootFilePath.c_str(), "RECREATE");
    if (checksFile.IsZombie()) {
        std::cerr << "[on_the_fly_checks] cannot open output ROOT: " << rootFilePath << std::endl;
        return;
    }

    const std::string dirName = "all_candidates";
    TDirectory *groupDir = checksFile.GetDirectory(dirName.c_str());
    if (groupDir) {
        checksFile.cd();
        checksFile.Delete((dirName + ";*").c_str());
    }
    groupDir = checksFile.mkdir(dirName.c_str());
    if (!groupDir) {
        checksFile.Close();
        return;
    }

    groupDir->cd();
    std::unordered_map<std::string, size_t> colIndex;
    for (size_t i = 0; i < qaColumns.size(); ++i) colIndex[qaColumns[i]] = i;

    for (const auto &var : variables) {
        auto it = colIndex.find(var);
        if (it == colIndex.end()) continue;
        const auto ax = ResolveQaAxis(var, axisPool);
        const std::string xTitle = ax.title.empty() ? var : ax.title;
        const std::string hTitle = ";" + xTitle + ";Counts";
        TH1D h(("h1_" + var).c_str(), hTitle.c_str(), ax.nBins, ax.min, ax.max);
        h.SetDirectory(nullptr);
        for (const auto &row : qaCandidates) {
            if (it->second < row.values.size()) h.Fill(row.values[it->second]);
        }
        h.Write("", TObject::kOverwrite);

        if (savePdf) {
            TCanvas c(("c_" + std::string(h.GetName())).c_str(), h.GetTitle(), 900, 700);
            h.Draw("HIST");
            c.SaveAs((pdfDir / (std::string(h.GetName()) + ".pdf")).string().c_str());
        }
    }

    for (const auto &p : pairs) {
        auto ix = colIndex.find(p.x);
        auto iy = colIndex.find(p.y);
        if (ix == colIndex.end() || iy == colIndex.end()) continue;
        const auto ax = ResolveQaAxis(p.x, axisPool);
        const auto ay = ResolveQaAxis(p.y, axisPool);
        const std::string hname = "h2_" + p.x + "_vs_" + p.y;
        const std::string xTitle = ax.title.empty() ? p.x : ax.title;
        const std::string yTitle = ay.title.empty() ? p.y : ay.title;
        const std::string hTitle = ";" + xTitle + ";" + yTitle + ";Counts";
        TH2D h2(hname.c_str(), hTitle.c_str(), ax.nBins, ax.min, ax.max, ay.nBins, ay.min, ay.max);
        h2.SetDirectory(nullptr);
        for (const auto &row : qaCandidates) {
            if (ix->second < row.values.size() && iy->second < row.values.size()) {
                h2.Fill(row.values[ix->second], row.values[iy->second]);
            }
        }
        h2.Write("", TObject::kOverwrite);

        if (savePdf) {
            TCanvas c(("c_" + hname).c_str(), hname.c_str(), 900, 700);
            h2.Draw("COLZ");
            c.SaveAs((pdfDir / (hname + ".pdf")).string().c_str());
        }
    }

    // Also persist the filtered QA candidates as a tree in the same output file.
    groupDir->cd();
    TTree tree("hypertriton_qa_all", "hypertriton_qa_all");
    std::vector<double> scalars(qaColumns.size(), 0.0);
    for (size_t ic = 0; ic < qaColumns.size(); ++ic) {
        tree.Branch(qaColumns[ic].c_str(), &scalars[ic]);
    }

    for (const auto &row : qaCandidates) {
        const size_t n = std::min(scalars.size(), row.values.size());
        for (size_t ic = 0; ic < n; ++ic) scalars[ic] = row.values[ic];
        for (size_t ic = n; ic < scalars.size(); ++ic) scalars[ic] = 0.0;
        tree.Fill();
    }
    tree.Write("", TObject::kOverwrite);

    checksFile.Close();
}

struct OnTheFlyChecksAccumulator {
    std::vector<std::string> columns;
    std::vector<std::string> variables;
    std::vector<Hist2DPair> pairs;
    std::unordered_map<std::string, AxisSpec> axisPool;
    std::unordered_map<std::string, std::unique_ptr<TH1D>> h1;
    std::unordered_map<std::string, std::unique_ptr<TH2D>> h2;
    bool saveTree{false};
    long long maxTreeEntriesPerBin{-1};
    std::vector<std::string> treeFiles;
    size_t treeFileCounter{0};

    void Init(const std::vector<std::string> &cols,
              const std::vector<std::string> &vars,
              const std::vector<Hist2DPair> &histPairs,
              const std::unordered_map<std::string, AxisSpec> &axes,
              bool saveQaTree,
              long long qaTreeMaxEntriesPerBin) {
        columns = cols;
        variables = vars.empty() ? cols : vars;
        pairs = histPairs;
        axisPool = axes;
        saveTree = saveQaTree;
        maxTreeEntriesPerBin = qaTreeMaxEntriesPerBin;

        for (const auto &var : variables) {
            if (var.empty()) continue;
            const auto ax = ResolveQaAxis(var, axisPool);
            const std::string xTitle = ax.title.empty() ? var : ax.title;
            const std::string hTitle = ";" + xTitle + ";Counts";
            auto hist = std::make_unique<TH1D>(("h1_" + var).c_str(), hTitle.c_str(), ax.nBins, ax.min, ax.max);
            hist->SetDirectory(nullptr);
            hist->SetStats(true);
            h1[var] = std::move(hist);
        }

        for (const auto &p : pairs) {
            if (p.x.empty() || p.y.empty()) continue;
            const auto ax = ResolveQaAxis(p.x, axisPool);
            const auto ay = ResolveQaAxis(p.y, axisPool);
            const std::string hname = "h2_" + p.x + "_vs_" + p.y;
            const std::string xTitle = ax.title.empty() ? p.x : ax.title;
            const std::string yTitle = ay.title.empty() ? p.y : ay.title;
            const std::string hTitle = ";" + xTitle + ";" + yTitle + ";Counts";
            auto hist = std::make_unique<TH2D>(hname.c_str(), hTitle.c_str(),
                                               ax.nBins, ax.min, ax.max,
                                               ay.nBins, ay.min, ay.max);
            hist->SetDirectory(nullptr);
            hist->SetStats(true);
            h2[p.x + "\t" + p.y] = std::move(hist);
        }

    }

    bool Ready() const {
        return !h1.empty() || !h2.empty();
    }

};

bool NodeHasColumn(ROOT::RDF::RNode &node, const std::string &col) {
    if (col.empty()) return false;
    try {
        (void)node.GetColumnType(col);
        return true;
    } catch (const std::exception &) {
        return false;
    }
}

void AccumulateOnTheFlyChecks(ROOT::RDF::RNode node,
                              OnTheFlyChecksAccumulator &acc) {
    if (!acc.Ready()) return;

    std::vector<std::pair<std::string, ROOT::RDF::RResultPtr<TH1D>>> h1Results;
    h1Results.reserve(acc.h1.size());
    for (const auto &var : acc.variables) {
        auto itHist = acc.h1.find(var);
        if (itHist == acc.h1.end()) continue;
        if (!NodeHasColumn(node, var)) continue;
        const auto ax = ResolveQaAxis(var, acc.axisPool);
        const std::string xTitle = ax.title.empty() ? var : ax.title;
        const std::string hTitle = ";" + xTitle + ";Counts";
        h1Results.emplace_back(var, node.Histo1D({("tmp_h1_" + var).c_str(), hTitle.c_str(), ax.nBins, ax.min, ax.max}, var));
    }

    std::vector<std::pair<std::string, ROOT::RDF::RResultPtr<TH2D>>> h2Results;
    h2Results.reserve(acc.h2.size());
    for (const auto &p : acc.pairs) {
        if (!NodeHasColumn(node, p.x) || !NodeHasColumn(node, p.y)) continue;
        const std::string key = p.x + "\t" + p.y;
        if (acc.h2.find(key) == acc.h2.end()) continue;
        const auto ax = ResolveQaAxis(p.x, acc.axisPool);
        const auto ay = ResolveQaAxis(p.y, acc.axisPool);
        const std::string hname = "tmp_h2_" + p.x + "_vs_" + p.y;
        const std::string xTitle = ax.title.empty() ? p.x : ax.title;
        const std::string yTitle = ay.title.empty() ? p.y : ay.title;
        const std::string hTitle = ";" + xTitle + ";" + yTitle + ";Counts";
        h2Results.emplace_back(key, node.Histo2D({hname.c_str(), hTitle.c_str(),
                                                  ax.nBins, ax.min, ax.max,
                                                  ay.nBins, ay.min, ay.max},
                                                 p.x, p.y));
    }

    for (auto &res : h1Results) {
        auto itHist = acc.h1.find(res.first);
        if (itHist != acc.h1.end() && itHist->second) {
            itHist->second->Add(res.second.GetPtr());
        }
    }
    for (auto &res : h2Results) {
        auto itHist = acc.h2.find(res.first);
        if (itHist != acc.h2.end() && itHist->second) {
            itHist->second->Add(res.second.GetPtr());
        }
    }

}

void SnapshotOnTheFlyQaTreeFromFile(const std::string &filePath,
                                    const std::string &treeName,
                                    const std::string &selection,
                                    OnTheFlyChecksAccumulator &acc) {
    if (!acc.saveTree || acc.columns.empty()) return;

    TFile inputFile(filePath.c_str(), "READ");
    if (inputFile.IsZombie()) {
        std::cerr << "[on_the_fly_checks] cannot open QA input file: " << filePath << "\n";
        return;
    }
    auto *inputTree = dynamic_cast<TTree *>(inputFile.Get(treeName.c_str()));
    if (!inputTree) {
        std::cerr << "[on_the_fly_checks] cannot find QA input tree: " << treeName << " in " << filePath << "\n";
        return;
    }

    std::vector<std::string> validColumns;
    validColumns.reserve(acc.columns.size());
    for (const auto &col : acc.columns) {
        if (inputTree->GetBranch(col.c_str()) || inputTree->GetLeaf(col.c_str())) validColumns.push_back(col);
    }
    if (validColumns.empty()) return;

    const std::filesystem::path tmpDir = std::filesystem::temp_directory_path() /
                                         ("h3l_onfly_qa_" + std::to_string(reinterpret_cast<std::uintptr_t>(&acc)));
    std::filesystem::create_directories(tmpDir);
    const std::filesystem::path tmpFile = tmpDir / ("hypertriton_qa_" + std::to_string(acc.treeFileCounter++) + ".root");

    TFile outFile(tmpFile.string().c_str(), "RECREATE");
    if (outFile.IsZombie()) {
        std::cerr << "[on_the_fly_checks] cannot create QA tree fragment: " << tmpFile << "\n";
        return;
    }
    TTree outTree("hypertriton_qa_all", "hypertriton_qa_all");
    std::vector<double> values(validColumns.size(), 0.0);
    for (size_t ic = 0; ic < validColumns.size(); ++ic) {
        outTree.Branch(validColumns[ic].c_str(), &values[ic]);
    }

    std::vector<std::unique_ptr<TTreeFormula>> valueForms;
    valueForms.reserve(validColumns.size());
    for (const auto &col : validColumns) {
        valueForms.emplace_back(std::make_unique<TTreeFormula>(("form_" + col).c_str(), col.c_str(), inputTree));
    }
    std::unique_ptr<TTreeFormula> selectionForm;
    if (!selection.empty()) {
        selectionForm = std::make_unique<TTreeFormula>("onfly_qa_selection", selection.c_str(), inputTree);
    }

    const Long64_t nEntries = inputTree->GetEntries();
    const Long64_t nLoop = (acc.maxTreeEntriesPerBin > 0)
                               ? std::min<Long64_t>(nEntries, static_cast<Long64_t>(acc.maxTreeEntriesPerBin))
                               : nEntries;
    for (Long64_t i = 0; i < nLoop; ++i) {
        inputTree->LoadTree(i);
        if (selectionForm) {
            selectionForm->UpdateFormulaLeaves();
            if (selectionForm->EvalInstance() == 0.0) continue;
        }
        for (size_t ic = 0; ic < valueForms.size(); ++ic) {
            valueForms[ic]->UpdateFormulaLeaves();
            values[ic] = valueForms[ic]->EvalInstance();
        }
        outTree.Fill();
    }
    outTree.Write("", TObject::kOverwrite);
    outFile.Close();

    acc.treeFiles.push_back(tmpFile.string());
}

void WriteOnTheFlyChecksOutput(const std::string &rootFilePath,
                               const OnTheFlyChecksAccumulator &acc,
                               bool savePdf,
                               const std::string &pdfBaseDir,
                               bool saveQaTree) {
    if (!acc.Ready()) return;

    const std::filesystem::path baseDir = std::filesystem::path(rootFilePath).parent_path();
    std::filesystem::path pdfDir;
    if (savePdf) {
        std::error_code ec;
        std::filesystem::remove_all(std::filesystem::path(pdfBaseDir), ec);
        pdfDir = std::filesystem::path(pdfBaseDir);
    }

    std::filesystem::create_directories(baseDir);
    if (savePdf) std::filesystem::create_directories(pdfDir);

    TFile checksFile(rootFilePath.c_str(), "RECREATE");
    if (checksFile.IsZombie()) {
        std::cerr << "[on_the_fly_checks] cannot open output ROOT: " << rootFilePath << std::endl;
        return;
    }

    const std::string dirName = "all_candidates";
    TDirectory *groupDir = checksFile.mkdir(dirName.c_str());
    if (!groupDir) {
        checksFile.Close();
        return;
    }
    groupDir->cd();
    const int oldOptStat = gStyle ? gStyle->GetOptStat() : 0;
    if (gStyle) gStyle->SetOptStat(1110);

    for (const auto &var : acc.variables) {
        auto it = acc.h1.find(var);
        if (it == acc.h1.end() || !it->second) continue;
        it->second->SetStats(true);
        it->second->Write("", TObject::kOverwrite);
        if (savePdf) {
            TCanvas c(("c_" + std::string(it->second->GetName())).c_str(), it->second->GetTitle(), 900, 700);
            it->second->Draw("HIST");
            c.SaveAs((pdfDir / (std::string(it->second->GetName()) + ".pdf")).string().c_str());
        }
    }

    for (const auto &p : acc.pairs) {
        const std::string key = p.x + "\t" + p.y;
        auto it = acc.h2.find(key);
        if (it == acc.h2.end() || !it->second) continue;
        it->second->SetStats(true);
        it->second->Write("", TObject::kOverwrite);
        if (savePdf) {
            TCanvas c(("c_" + std::string(it->second->GetName())).c_str(), it->second->GetTitle(), 900, 700);
            it->second->Draw("COLZ");
            c.SaveAs((pdfDir / (std::string(it->second->GetName()) + ".pdf")).string().c_str());
        }
    }

    if (saveQaTree) {
        if (acc.treeFiles.empty()) {
            std::cout << "[on_the_fly_checks] save_hypertriton_qa_tree=true, but no QA tree fragments were produced.\n";
        } else {
            groupDir->cd();
            TChain chain("hypertriton_qa_all");
            for (const auto &file : acc.treeFiles) chain.Add(file.c_str());
            if (chain.GetEntries() > 0) {
                std::unique_ptr<TTree> mergedTree(chain.CloneTree(-1, "fast"));
                if (mergedTree) {
                    mergedTree->SetName("hypertriton_qa_all");
                    mergedTree->SetTitle("hypertriton_qa_all");
                    mergedTree->Write("", TObject::kOverwrite);
                }
            }
        }
    }

    checksFile.Close();
    if (gStyle) gStyle->SetOptStat(oldOptStat);

    for (const auto &file : acc.treeFiles) {
        std::error_code ec;
        std::filesystem::remove(file, ec);
    }
    if (!acc.treeFiles.empty()) {
        std::error_code ec;
        std::filesystem::remove(std::filesystem::path(acc.treeFiles.front()).parent_path(), ec);
    }
}

} // namespace
} // namespace UnifiedAnalysis
