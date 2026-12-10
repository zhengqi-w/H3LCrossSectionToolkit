#pragma once

#include "h3l/core/RootTypes.h"

namespace GeneralHelper {

inline std::vector<TH1*> CopyTH1Vector(const std::vector<TH1*>& src, const std::string& suffix = "_copy") {
    std::vector<TH1*> out;
    out.reserve(src.size());
    for (size_t i = 0; i < src.size(); ++i) {
        TH1* h = src[i];
        if (!h) { out.push_back(nullptr); continue; }
        const char* name = h->GetName() ? h->GetName() : Form("hist_%zu", i);
        std::string newName = std::string(name) + suffix;
        // try cloning to TH1 directly
        TH1* c = dynamic_cast<TH1*>(h->Clone(newName.c_str()));
        if (c) {
            c->SetDirectory(nullptr);
            out.push_back(c);
            continue;
        }
        // fallback: create TH1 with same binning and copy contents
        else {
            std::cout << "Warning: histogram " << name << " is not TH1, performing manual copy to TH1D.\n";
            int nb = h->GetNbinsX();
            double xmin = h->GetXaxis()->GetXmin();
            double xmax = h->GetXaxis()->GetXmax();
            TH1D* nf = new TH1D(newName.c_str(), h->GetTitle() ? h->GetTitle() : newName.c_str(), nb, xmin, xmax);
            nf->SetDirectory(nullptr);
            for (int b = 1; b <= nb; ++b) {
                nf->SetBinContent(b, h->GetBinContent(b));
                nf->SetBinError(b, h->GetBinError(b));
            }
            out.push_back(nf);
        } 
    }
    return out;
}

inline void EnsureDir(const std::string& path) {
    std::filesystem::path p(path);
    if (!std::filesystem::exists(p)) {
        std::error_code ec;
        if (!std::filesystem::create_directories(p, ec)) {
            if (ec) {
                std::cerr << "Error creating directory " << p 
                          << ": " << ec.message() << std::endl;
            }
        } else {
            std::cout << "Created directory: " << p << std::endl;
        }
    }
}

} // namespace GeneralHelper
