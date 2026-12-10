#ifndef FROZEN_ABSORPTION_REPLAY_H
#define FROZEN_ABSORPTION_REPLAY_H

#include "h3l/corrections/BinnedCorrections.h"

#include <TDirectory.h>
#include <TH1D.h>

#include <filesystem>
#include <string>
#include <vector>

namespace UnifiedAnalysis {

struct FrozenAbsorptionGroup {
    std::vector<BinValueWithError> bins;
    std::vector<double> errorSquares;
};

inline std::string FrozenAbsorptionFileFromConfig(const GeneralHelper::Json &cfg) {
    const auto corrections = cfg.value("analysis", GeneralHelper::Json::object())
                                .value("corrections", GeneralHelper::Json::object());
    const std::string file = corrections.value("frozen_absorption_file", std::string());
    if (!file.empty() && !cfg.value("execution", GeneralHelper::Json::object()).value("validation_replay", false)) {
        throw std::runtime_error("frozen_absorption_file is validation-only: execution.validation_replay=true is required");
    }
    return file;
}

inline FrozenAbsorptionGroup ReadFrozenAbsorptionGroup(const std::string &filePath,
                                                       const std::string &mode,
                                                       const std::string &isMatter,
                                                       const std::string &group,
                                                       const std::vector<double> &edges) {
    const auto fail = [](const std::string &message) {
        throw std::runtime_error("Frozen absorption replay: " + message);
    };
    const std::filesystem::path requested(filePath);
    if (!requested.is_absolute()) fail("source path must already be absolute");
    if (mode != "bdt_spectrum" && mode != "topology_spectrum" && mode != "pt_ct" &&
        mode != "rad_ct" && mode != "ct_single") fail("unsupported mode: " + mode);
    if (isMatter != "both" && isMatter != "matter" && isMatter != "antimatter")
        fail("invalid matter state: " + isMatter);
    if (group.empty() || group.find_first_of("/\\;") != std::string::npos)
        fail("invalid group name: " + group);
    if (edges.size() < 2) fail("at least two axis edges are required");
    for (size_t i = 0; i < edges.size(); ++i) {
        if (!std::isfinite(edges[i]) || (i && edges[i] <= edges[i - 1]))
            fail("axis edges must be finite and strictly increasing");
    }
    const auto source = std::filesystem::canonical(requested);
    // Legacy spectrum.root has no embedded species/mode metadata. Its standard
    // directory identity is mandatory; a renamed, anonymous histogram is unsafe.
    if (source.filename() != "spectrum.root" || source.parent_path().filename() != isMatter ||
        source.parent_path().parent_path().filename() != mode)
        fail("source must be stored at <mode>/<matter-state>/spectrum.root matching the requested analysis");

    TDirectory::TContext context;
    TFile input(source.string().c_str(), "READ");
    if (input.IsZombie()) fail("cannot open " + source.string());
    const std::string objectPath = group + "/std/h_absorption";
    auto *histogram = dynamic_cast<TH1D *>(input.Get(objectPath.c_str()));
    if (!histogram || histogram->GetDimension() != 1) fail("missing TH1D: " + objectPath);
    const int bins = static_cast<int>(edges.size() - 1);
    if (histogram->GetNbinsX() != bins) fail("bin count mismatch: " + objectPath);
    for (int edge = 0; edge <= bins; ++edge) {
        if (histogram->GetXaxis()->GetBinLowEdge(edge + 1) != edges[static_cast<size_t>(edge)])
            fail("exact axis-edge mismatch at edge " + std::to_string(edge) + ": " + objectPath);
    }
    if (histogram->GetSumw2N() != bins + 2) fail("missing stored error variances: " + objectPath);
    FrozenAbsorptionGroup result;
    result.bins.reserve(static_cast<size_t>(bins));
    result.errorSquares.reserve(static_cast<size_t>(bins));
    for (int bin = 1; bin <= bins; ++bin) {
        const double value = histogram->GetBinContent(bin);
        const double error = histogram->GetBinError(bin);
        const double variance = histogram->GetSumw2()->At(bin);
        if (!std::isfinite(value) || value <= 0.0 || !std::isfinite(error) || error < 0.0 ||
            !std::isfinite(variance) || variance < 0.0)
            fail("nonpositive/nonfinite factor or invalid error at bin " + std::to_string(bin) + ": " + objectPath);
        result.bins.push_back({value, error});
        result.errorSquares.push_back(variance);
    }
    return result;
}

} // namespace UnifiedAnalysis

#endif // FROZEN_ABSORPTION_REPLAY_H
