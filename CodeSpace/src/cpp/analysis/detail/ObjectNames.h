#pragma once

#include "Dependencies.h"
#include "Groups.h"

namespace UnifiedAnalysis { namespace {

std::string SanitizeName(const std::string &input) {
    std::string out = input;
    for (char &c : out) {
        if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_') c = '_';
    }
    return out;
}

AxisSpec ResolveQaAxis(const std::string &var,
                       const std::unordered_map<std::string, AxisSpec> &axisPool) {
    auto it = axisPool.find(var);
    if (it != axisPool.end()) return it->second;
    AxisSpec ax;
    ax.title = var;
    if (var == "fPt") {
        ax = AxisSpec{80, 0.0, 12.0, var};
    } else if (var == "fCt") {
        ax = AxisSpec{80, 0.0, 40.0, var};
    } else if (var == "fCosPA") {
        ax = AxisSpec{100, 0.95, 1.0, var};
    } else if (var == "fNSigmaHe") {
        ax = AxisSpec{100, -10.0, 10.0, var};
    }
    return ax;
}

std::string MakeSysSubBinName(const std::string &mode, const BinPlanItem &item) {
    if (mode == "pt_ct" || mode == "rad_ct" || mode == "ct_single") {
        return BuildRangeLabel("ct", item.ctMin, item.ctMax);
    }
    return BuildRangeLabel("pt", item.ptMin, item.ptMax);
}

} // namespace
} // namespace UnifiedAnalysis
