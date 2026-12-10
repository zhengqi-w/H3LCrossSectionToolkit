#pragma once

#include "h3l/core/RootTypes.h"

namespace GeneralHelper {

template <typename RDFType>
inline auto ReWeightSpectrum(RDFType rdf, TF1* distribution, const std::string& varName, TRandom* randGen = nullptr)
{
    if (!distribution) {
        throw std::runtime_error("Distribution TF1 pointer is null");
    }
    if (!randGen) {
        randGen = gRandom;
    }
    float max_bw = distribution->GetMaximum();
    if (max_bw <= 0) {
        throw std::runtime_error("Distribution maximum <= 0");
    }
    return rdf.Define("rej", [distribution, randGen, max_bw](float x) {
        return (randGen->Uniform() > distribution->Eval(x)/max_bw) ? -1 : 1;
    }, {varName}).Filter([](int rej) { return rej >= 0; }, {"rej"});
}

} // namespace GeneralHelper
