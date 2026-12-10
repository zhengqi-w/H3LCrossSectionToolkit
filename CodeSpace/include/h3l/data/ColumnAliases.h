#pragma once

#include <ROOT/RDataFrame.hxx>
#include <array>
#include <utility>

namespace GeneralHelper {

// Updated AO2D productions use mixed-case detector prefixes. Alias only
// missing canonical names, preserving the input values and their ROOT types.
// Existing canonical columns always take precedence when both are present.
inline ROOT::RDF::RNode AddCanonicalColumnAliases(ROOT::RDF::RNode node) {
    constexpr std::array<std::pair<const char *, const char *>, 10> aliases{{
        {"fTPCmomHe", "fTpcMomHe"},
        {"fTPCmomPi", "fTpcMomPi"},
        {"fTPCsignalHe", "fTpcSignalHe"},
        {"fTPCsignalPi", "fTpcSignalPi"},
        {"fTPCChi2He", "fTpcChi2He"},
        {"fITSChi2He", "fItsChi2He"},
        {"fITSChi2Pi", "fItsChi2Pi"},
        {"fTOFMass", "fTofMass"},
        {"fITSclusterSizesHe", "fItsClusterSizesHe"},
        {"fITSclusterSizesPi", "fItsClusterSizesPi"},
    }};
    for (const auto &names : aliases) {
        if (!node.HasColumn(names.first) && node.HasColumn(names.second))
            node = node.Alias(names.first, names.second);
    }
    return node;
}

} // namespace GeneralHelper
