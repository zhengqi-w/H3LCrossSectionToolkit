#pragma once

#include "h3l/core/RootTypes.h"

namespace GeneralHelper {

struct WorkingPointResult {
    double score = 0.0;
    double eff = 0.0;
    double significance = 0.0;
    bool found = false;
};

inline bool IsWpBinSet(double minv, double maxv, double eps = 1e-6) {
    return (std::abs(minv - (-1.0)) >= eps) && (std::abs(maxv - (-1.0)) >= eps);
}

inline bool MatchEdge(double a, double b, double eps = 1e-6) {
    return std::abs(a - b) < eps;
}

// Simple parser: turn a whitespace separated numeric line into a vector<double>
inline std::vector<double> ParseNumbers(const std::string &line) {
    std::istringstream iss(line);
    std::vector<double> vals;
    double v;
    while (iss >> v) {
        vals.push_back(v);
    }
    return vals;
}

// Unified WP lookup.
// Supports layouts:
//  (1) cenMin cenMax ptMin ptMax ctMin ctMax score eff sig        (>=9)
//  (2) cenMin cenMax ptMin ptMax score eff sig                     (>=7)
//  (3) ptMin ptMax ctMin ctMax score eff sig                       (>=7)
//  (4) ptMin ptMax ctMin ctMax score eff                           (>=6)
//  (5) ptMin ptMax score eff [sig]                                 (>=4)
//  (6) ctMin ctMax score eff [sig]                                 (>=4)
// Sentinel -1 -1 is treated as wildcard for centrality in file/query.
inline WorkingPointResult GetWp(const std::string &wpFile,
                                double cenMin = -1.0, double cenMax = -1.0,
                                double ptMin = -1.0, double ptMax = -1.0,
                                double ctMin = -1.0, double ctMax = -1.0) {
    std::ifstream in(wpFile);
    if (!in.is_open()) {
        std::cerr << "[GetWp] Cannot open WP file: " << wpFile << "\n";
        return {};
    }

    WorkingPointResult res;
    const double eps = 1e-6;
    const bool needCen = IsWpBinSet(cenMin, cenMax, eps);
    const bool needPt = IsWpBinSet(ptMin, ptMax, eps);
    const bool needCt = IsWpBinSet(ctMin, ctMax, eps);

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        const auto vals = ParseNumbers(line);
        if (vals.size() < 4) continue;

        auto fillResult = [&](int iScore, int iEff, int iSig) {
            res.score = (iScore >= 0 && iScore < static_cast<int>(vals.size())) ? vals[iScore] : 0.0;
            res.eff = (iEff >= 0 && iEff < static_cast<int>(vals.size())) ? vals[iEff] : 0.0;
            res.significance = (iSig >= 0 && iSig < static_cast<int>(vals.size())) ? vals[iSig] : 0.0;
            res.found = true;
        };

        // (1) full: cen+pt+ct + score/eff/sig
        if (vals.size() >= 9) {
            const double cCenMin = vals[0], cCenMax = vals[1];
            const double cPtMin  = vals[2], cPtMax  = vals[3];
            const double cCtMin  = vals[4], cCtMax  = vals[5];

            const bool cenMatch = !needCen ||
                                  ((MatchEdge(cCenMin, -1.0, eps) && MatchEdge(cCenMax, -1.0, eps)) ||
                                   (MatchEdge(cenMin, -1.0, eps) && MatchEdge(cenMax, -1.0, eps)) ||
                                   (MatchEdge(cCenMin, cenMin, eps) && MatchEdge(cCenMax, cenMax, eps)));
            const bool ptMatch = !needPt || (MatchEdge(cPtMin, ptMin, eps) && MatchEdge(cPtMax, ptMax, eps));
            const bool ctMatch = !needCt || (MatchEdge(cCtMin, ctMin, eps) && MatchEdge(cCtMax, ctMax, eps));
            if (cenMatch && ptMatch && ctMatch) {
                fillResult(6, 7, 8);
                break;
            }
            continue;
        }

        // (2)/(3): 4 edges + score/eff/sig
        if (vals.size() >= 7) {
            const double a0 = vals[0], a1 = vals[1], a2 = vals[2], a3 = vals[3];

            // prefer cen+pt if query asks for cen+pt only
            if (needCen && needPt && !needCt) {
                if (MatchEdge(a0, cenMin, eps) && MatchEdge(a1, cenMax, eps) &&
                    MatchEdge(a2, ptMin, eps)  && MatchEdge(a3, ptMax, eps)) {
                    fillResult(4, 5, 6);
                    break;
                }
            }

            // prefer pt+ct if query asks for pt+ct
            if (needPt && needCt) {
                if (MatchEdge(a0, ptMin, eps) && MatchEdge(a1, ptMax, eps) &&
                    MatchEdge(a2, ctMin, eps) && MatchEdge(a3, ctMax, eps)) {
                    fillResult(4, 5, 6);
                    break;
                }
            }

            // fallback for pt single / ct single:
            // - pt single may come from [pt ct ...] (a0,a1) or [cen pt ...] (a2,a3)
            // - ct single may come from [pt ct ...] (a2,a3) or [ct ...] (a0,a1)
            if (needPt && !needCt && !needCen) {
                if ((MatchEdge(a0, ptMin, eps) && MatchEdge(a1, ptMax, eps)) ||
                    (MatchEdge(a2, ptMin, eps) && MatchEdge(a3, ptMax, eps))) {
                    fillResult(4, 5, 6);
                    break;
                }
            }
            if (needCt && !needPt && !needCen) {
                if ((MatchEdge(a2, ctMin, eps) && MatchEdge(a3, ctMax, eps)) ||
                    (MatchEdge(a0, ctMin, eps) && MatchEdge(a1, ctMax, eps))) {
                    fillResult(4, 5, 6);
                    break;
                }
            }
            continue;
        }

        // (4): 4 edges + score/eff (no significance)
        if (vals.size() >= 6) {
            const double a0 = vals[0], a1 = vals[1], a2 = vals[2], a3 = vals[3];
            if (needPt && needCt && MatchEdge(a0, ptMin, eps) && MatchEdge(a1, ptMax, eps) &&
                MatchEdge(a2, ctMin, eps) && MatchEdge(a3, ctMax, eps)) {
                fillResult(4, 5, -1);
                break;
            }
            if (needCen && needPt && !needCt &&
                MatchEdge(a0, cenMin, eps) && MatchEdge(a1, cenMax, eps) &&
                MatchEdge(a2, ptMin, eps) && MatchEdge(a3, ptMax, eps)) {
                fillResult(4, 5, -1);
                break;
            }
            continue;
        }

        // (5)/(6): single-dimension bins
        if (vals.size() >= 4) {
            const double a0 = vals[0], a1 = vals[1];
            const int iSig = (vals.size() >= 5) ? 4 : -1;
            if (needPt && !needCt && !needCen && MatchEdge(a0, ptMin, eps) && MatchEdge(a1, ptMax, eps)) {
                fillResult(2, 3, iSig);
                break;
            }
            if (needCt && !needPt && !needCen && MatchEdge(a0, ctMin, eps) && MatchEdge(a1, ctMax, eps)) {
                fillResult(2, 3, iSig);
                break;
            }
        }
    }
    return res;
}

// Look up WP by centrality and pT bin in a file shaped like WorkingPoint_Spectrum*.txt
// Columns: cenMin cenMax ptMin ptMax best_score best_eff max_significance
inline WorkingPointResult GetWpForCenPt(const std::string &wpFile,
                                        double cenMin, double cenMax,
                                        double ptMin, double ptMax) {
    return GetWp(wpFile, cenMin, cenMax, ptMin, ptMax, -1.0, -1.0);
}

// Look up WP by pT/ct bin (optionally centrality) in a file like WorkingPoint_Crosssection*.txt
// Supports two layouts:
//  (a) ptMin ptMax ctMin ctMax score eff sig          (7 columns)
//  (b) cenMin cenMax ptMin ptMax ctMin ctMax score eff sig (9 columns, cen may be -1 -1 for wildcard)
inline WorkingPointResult GetWpForPtCt(const std::string &wpFile,
                                       double ptMin, double ptMax,
                                       double ctMin, double ctMax,
                                       double cenMin = -1.0, double cenMax = -1.0) {
    return GetWp(wpFile, cenMin, cenMax, ptMin, ptMax, ctMin, ctMax);
}

// Look up WP for ct-only bins (ctMin ctMax ...)
inline WorkingPointResult GetWpForCtSingle(const std::string &wpFile,
                                           double ctMin, double ctMax) {
    return GetWp(wpFile, -1.0, -1.0, -1.0, -1.0, ctMin, ctMax);
}

// Look up WP for pt-only bins (ptMin ptMax ...)
inline WorkingPointResult GetWpForPtSingle(const std::string &wpFile,
                                           double ptMin, double ptMax) {
    return GetWp(wpFile, -1.0, -1.0, ptMin, ptMax, -1.0, -1.0);
}

} // namespace GeneralHelper
