#pragma once

#include "Dependencies.h"
#include "RunConfiguration.h"

namespace UnifiedAnalysis { namespace {

std::string BuildRangeLabel(const std::string &prefix, double v1, double v2) {
    std::ostringstream os;
    os << prefix << '_' << v1 << '_' << v2;
    return os.str();
}

std::string FormatTitleNumber(double v) {
    std::ostringstream os;
    os << std::setprecision(6) << std::defaultfloat << v;
    return os.str();
}

std::string BuildSimpleBinTitle(const BinPlanItem &item) {
    std::vector<std::string> parts;
    if (item.hasCen) {
        parts.push_back("Centrality " + FormatTitleNumber(item.cenMin) + "-" + FormatTitleNumber(item.cenMax) + "%");
    }
    if (item.hasPt) {
        parts.push_back("p_{T} " + FormatTitleNumber(item.ptMin) + "-" + FormatTitleNumber(item.ptMax) + " GeV/c");
    }
    if (item.hasRad) {
        parts.push_back("DecayRadius " + FormatTitleNumber(item.radMin) + "-" + FormatTitleNumber(item.radMax) + " cm");
    }
    if (item.hasCt) {
        parts.push_back("ct " + FormatTitleNumber(item.ctMin) + "-" + FormatTitleNumber(item.ctMax) + " cm");
    }
    if (parts.empty()) return item.label;

    std::string out;
    for (size_t i = 0; i < parts.size(); ++i) {
        if (i) out += " ";
        out += parts[i];
    }
    return out;
}

std::string BuildSimpleGroupTitle(const std::vector<BinPlanItem> &items,
                                  const std::string &fallbackLabel) {
    if (items.empty()) return fallbackLabel;
    if (items.size() == 1) return BuildSimpleBinTitle(items.front());

    const auto &first = items.front();
    bool sameCen = first.hasCen;
    bool samePt = first.hasPt;
    bool sameRad = first.hasRad;
    bool sameCt = first.hasCt;
    for (size_t i = 1; i < items.size(); ++i) {
        const auto &it = items[i];
        sameCen = sameCen && it.hasCen && it.cenMin == first.cenMin && it.cenMax == first.cenMax;
        samePt = samePt && it.hasPt && it.ptMin == first.ptMin && it.ptMax == first.ptMax;
        sameRad = sameRad && it.hasRad && it.radMin == first.radMin && it.radMax == first.radMax;
        sameCt = sameCt && it.hasCt && it.ctMin == first.ctMin && it.ctMax == first.ctMax;
    }

    BinPlanItem fixed;
    fixed.label = fallbackLabel;
    fixed.hasCen = sameCen;
    fixed.hasPt = samePt;
    fixed.hasRad = sameRad;
    fixed.hasCt = sameCt;
    fixed.cenMin = first.cenMin;
    fixed.cenMax = first.cenMax;
    fixed.ptMin = first.ptMin;
    fixed.ptMax = first.ptMax;
    fixed.radMin = first.radMin;
    fixed.radMax = first.radMax;
    fixed.ctMin = first.ctMin;
    fixed.ctMax = first.ctMax;

    const std::string title = BuildSimpleBinTitle(fixed);
    if (!title.empty() && title != fallbackLabel) return title;
    return BuildSimpleBinTitle(first);
}

struct GroupContext {
    std::string key;
    std::string dirName;
    std::vector<BinPlanItem> items;
};

std::string ResolveAcceptanceMcFileForGroup(const RunConfig &runCfg, const GroupContext &) {
    return runCfg.mcFileForAcceptance;
}

bool IsAbsorptionCorrectionEnabled(const RunConfig &runCfg) {
    // add_absorption_correction switch is currently defined for lifetime-like profiles.
    if (runCfg.mode == "pt_ct" || runCfg.mode == "rad_ct" || runCfg.mode == "ct_single") {
        return runCfg.addAbsorptionCorrectionPtCt;
    }
    return true;
}

std::vector<GroupContext> BuildGroups(const std::string &mode, const BinPlan &plan) {
    std::map<std::string, GroupContext> grouped;

    for (const auto &item : plan.items) {
        GroupContext ctx;
        if (mode == "bdt_spectrum" || mode == "topology_spectrum") {
            ctx.key = BuildRangeLabel("cen", item.cenMin, item.cenMax);
            ctx.dirName = ctx.key;
        } else if (mode == "pt_ct") {
            if (item.hasCen) {
                std::ostringstream os;
                os << BuildRangeLabel("cen", item.cenMin, item.cenMax) << "_"
                   << BuildRangeLabel("pt", item.ptMin, item.ptMax);
                ctx.key = os.str();
                ctx.dirName = ctx.key;
            } else {
                ctx.key = BuildRangeLabel("pt", item.ptMin, item.ptMax);
                ctx.dirName = ctx.key;
            }
        } else if (mode == "rad_ct") {
            ctx.key = BuildRangeLabel("rad", item.radMin, item.radMax);
            ctx.dirName = ctx.key;
        } else {
            ctx.key = "ct_single";
            ctx.dirName = "ct_single";
        }

        auto it = grouped.find(ctx.key);
        if (it == grouped.end()) {
            grouped[ctx.key] = ctx;
        }
        grouped[ctx.key].items.push_back(item);
    }

    std::vector<GroupContext> out;
    out.reserve(grouped.size());
    for (auto &kv : grouped) {
        auto &items = kv.second.items;
        if (mode == "ct_single" || mode == "pt_ct" || mode == "rad_ct") {
            std::sort(items.begin(), items.end(), [](const BinPlanItem &a, const BinPlanItem &b) { return a.ctMin < b.ctMin; });
        } else {
            std::sort(items.begin(), items.end(), [](const BinPlanItem &a, const BinPlanItem &b) { return a.ptMin < b.ptMin; });
        }
        out.push_back(std::move(kv.second));
    }
    return out;
}

std::vector<double> BuildAxisEdges(const std::string &mode, const std::vector<BinPlanItem> &items) {
    std::vector<double> edges;
    edges.reserve(items.size() + 1);
    if (items.empty()) return edges;

    const bool useCtAxis = (mode == "ct_single" || mode == "pt_ct" || mode == "rad_ct");
    edges.push_back(useCtAxis ? items.front().ctMin : items.front().ptMin);
    for (const auto &item : items) {
        edges.push_back(useCtAxis ? item.ctMax : item.ptMax);
    }
    return edges;
}

GeneralHelper::WorkingPointResult GetWorkingPointForItem(const std::string &mode,
                                                          const std::string &wpFile,
                                                          const BinPlanItem &item) {
    if (wpFile.empty()) return GeneralHelper::WorkingPointResult{};

    if (mode == "ct_single") {
        return GeneralHelper::GetWpForCtSingle(wpFile, item.ctMin, item.ctMax);
    }
    if (mode == "pt_ct") {
        return GeneralHelper::GetWpForPtCt(wpFile, item.ptMin, item.ptMax, item.ctMin, item.ctMax, item.cenMin, item.cenMax);
    }
    if (mode == "rad_ct") {
        return GeneralHelper::GetWp(wpFile, -1.0, -1.0, item.radMin, item.radMax, item.ctMin, item.ctMax);
    }
    return GeneralHelper::GetWpForCenPt(wpFile, item.cenMin, item.cenMax, item.ptMin, item.ptMax);
}

} // namespace
} // namespace UnifiedAnalysis
