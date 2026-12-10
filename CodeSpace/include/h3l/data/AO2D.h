#pragma once

#include "h3l/core/RootTypes.h"

namespace GeneralHelper {

inline void fillChainFromAO2D(TChain &chain, TFile* file)
{
    if (!file || file->IsZombie()) {
        std::cerr << "Invalid TFile pointer!" << std::endl;
        return;
    }
    TString fileName = file->GetName();
    TIter nextKey(file->GetListOfKeys());
    TKey* key = nullptr;
    while ((key = (TKey*)nextKey())) {
        TString keyName = key->GetName();
        if (keyName.BeginsWith("DF_")) {
            TString fullPath = fileName + "/" + keyName + "/" + chain.GetName();
            TObject* obj = file->Get((keyName + "/" + chain.GetName()));
            if (!obj) {
                std::cerr << "Warning: tree " << chain.GetName()
                          << " not found in " << keyName << std::endl;
                continue;
            }
            chain.Add(fullPath);
        }
    }
}

} // namespace GeneralHelper
