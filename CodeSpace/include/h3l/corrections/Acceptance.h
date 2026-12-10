#ifndef ACCEPTANCE_HELPER_H
#define ACCEPTANCE_HELPER_H

// Helper to compute acceptance histograms from an MC RDataFrame.
// Header-only, optimized to book all histograms first and trigger the
// event loop only once at the end, minimizing memory and CPU overhead.

#include <ROOT/RDataFrame.hxx>
#include <TH1D.h>
#include <array>
#include <functional>
#include <iomanip>
#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>
#include <utility>

namespace AcceptanceHelper {

// Result container supporting four scenarios and matter/antimatter splits:
// 1) acc vs pt (1D pt bins)
// 2) acc vs ct (1D ct bins)
// 3) acc vs ct per-pt-bin (1D pt bins + per-pt ct bins)
// 4) acc vs pt per-centrality-bin (1D centrality bins + per-cent pt bins)
struct AcceptanceResult {
    // scenario 1 (both + matter + antimatter)
    TH1D* evsel_pt_both = nullptr;
    TH1D* reco_pt_both  = nullptr;
    TH1D* acc_pt_both   = nullptr;

    TH1D* evsel_pt_matter = nullptr;
    TH1D* reco_pt_matter  = nullptr;
    TH1D* acc_pt_matter   = nullptr;

    TH1D* evsel_pt_antimatter = nullptr;
    TH1D* reco_pt_antimatter  = nullptr;
    TH1D* acc_pt_antimatter   = nullptr;

    // scenario 2 (both + matter + antimatter)
    TH1D* evsel_ct_both = nullptr;
    TH1D* reco_ct_both  = nullptr;
    TH1D* acc_ct_both   = nullptr;

    TH1D* evsel_ct_matter = nullptr;
    TH1D* reco_ct_matter  = nullptr;
    TH1D* acc_ct_matter   = nullptr;

    TH1D* evsel_ct_antimatter = nullptr;
    TH1D* reco_ct_antimatter  = nullptr;
    TH1D* acc_ct_antimatter   = nullptr;

    // scenario 3 (per-pt: both + matter + antimatter)
    std::vector<TH1D*> evsel_ct_per_pt;           // size = nPtBins
    std::vector<TH1D*> reco_ct_per_pt;            // size = nPtBins
    std::vector<TH1D*> acc_ct_per_pt;             // size = nPtBins
    std::vector<TH1D*> evsel_ct_per_pt_matter;    // size = nPtBins
    std::vector<TH1D*> reco_ct_per_pt_matter;     // size = nPtBins
    std::vector<TH1D*> acc_ct_per_pt_matter;      // size = nPtBins
    std::vector<TH1D*> evsel_ct_per_pt_antimatter;// size = nPtBins
    std::vector<TH1D*> reco_ct_per_pt_antimatter; // size = nPtBins
    std::vector<TH1D*> acc_ct_per_pt_antimatter;  // size = nPtBins

    // scenario 4 (per-cent: both + matter + antimatter)
    std::vector<TH1D*> evsel_pt_per_cent;           // size = nCentBins
    std::vector<TH1D*> reco_pt_per_cent;            // size = nCentBins
    std::vector<TH1D*> acc_pt_per_cent;             // size = nCentBins
    std::vector<TH1D*> evsel_pt_per_cent_matter;    // size = nCentBins
    std::vector<TH1D*> reco_pt_per_cent_matter;     // size = nCentBins
    std::vector<TH1D*> acc_pt_per_cent_matter;      // size = nCentBins
    std::vector<TH1D*> evsel_pt_per_cent_antimatter;// size = nCentBins
    std::vector<TH1D*> reco_pt_per_cent_antimatter; // size = nCentBins
    std::vector<TH1D*> acc_pt_per_cent_antimatter;  // size = nCentBins

    void Clear() {
        auto clearHist = [](TH1D *&h) {
            if (h) {
                delete h;
                h = nullptr;
            }
        };
        auto clearVec = [&](std::vector<TH1D*> &vec) {
            for (auto &ptr : vec) {
                clearHist(ptr);
            }
            vec.clear();
        };

        clearHist(evsel_pt_both);
        clearHist(reco_pt_both);
        clearHist(acc_pt_both);
        clearHist(evsel_pt_matter);
        clearHist(reco_pt_matter);
        clearHist(acc_pt_matter);
        clearHist(evsel_pt_antimatter);
        clearHist(reco_pt_antimatter);
        clearHist(acc_pt_antimatter);

        clearHist(evsel_ct_both);
        clearHist(reco_ct_both);
        clearHist(acc_ct_both);
        clearHist(evsel_ct_matter);
        clearHist(reco_ct_matter);
        clearHist(acc_ct_matter);
        clearHist(evsel_ct_antimatter);
        clearHist(reco_ct_antimatter);
        clearHist(acc_ct_antimatter);

        clearVec(evsel_ct_per_pt);
        clearVec(reco_ct_per_pt);
        clearVec(acc_ct_per_pt);
        clearVec(evsel_ct_per_pt_matter);
        clearVec(reco_ct_per_pt_matter);
        clearVec(acc_ct_per_pt_matter);
        clearVec(evsel_ct_per_pt_antimatter);
        clearVec(reco_ct_per_pt_antimatter);
        clearVec(acc_ct_per_pt_antimatter);

        clearVec(evsel_pt_per_cent);
        clearVec(reco_pt_per_cent);
        clearVec(acc_pt_per_cent);
        clearVec(evsel_pt_per_cent_matter);
        clearVec(reco_pt_per_cent_matter);
        clearVec(acc_pt_per_cent_matter);
        clearVec(evsel_pt_per_cent_antimatter);
        clearVec(reco_pt_per_cent_antimatter);
        clearVec(acc_pt_per_cent_antimatter);
    }
};

inline bool HasColumn(ROOT::RDF::RNode df, const std::string &col) {
    return df.HasColumn(col);
}

inline TH1D* BuildAcceptanceHistogram(TH1D* reco, TH1D* evsel, const std::string &name) {
    if (!reco || !evsel) return nullptr;
    auto *acc = static_cast<TH1D*>(reco->Clone(name.c_str()));
    acc->SetDirectory(nullptr);
    acc->Divide(reco, evsel, 1.0, 1.0, "B");
    return acc;
}

namespace detail {

inline void ValidateEdges(const std::vector<double> &edges) {
    if (edges.size() < 2 ||
        !std::all_of(edges.begin(), edges.end(), [](double x) { return std::isfinite(x); }) ||
        std::adjacent_find(edges.begin(), edges.end(), std::greater_equal<double>()) != edges.end()) {
        throw std::runtime_error("AcceptanceHelper: bin edges must be finite and strictly increasing");
    }
}

inline std::string RangeCut(const std::string &column, double low, double high) {
    std::ostringstream cut;
    cut << std::setprecision(17) << "(" << column << " >= " << low
        << " && " << column << " < " << high << ")";
    return cut.str();
}

inline ROOT::RDF::RNode InBin(ROOT::RDF::RNode node, const std::string &column,
                             double low, double high) {
    return node.Filter(RangeCut(column, low, high), RangeCut(column, low, high));
}

// Keep the established optional-flag fallback: an absent flag passes.
inline std::string FlagCut(ROOT::RDF::RNode node, const std::string &column) {
    return HasColumn(node, column) ? "(" + column + " != 0)" : "true";
}

struct BookedCounts {
    std::array<ROOT::RDF::RResultPtr<TH1D>, 3> denominator;
    std::array<ROOT::RDF::RResultPtr<TH1D>, 3> numerator;

    void Store(const std::array<TH1D**, 3> &den, const std::array<TH1D**, 3> &num,
               const std::array<TH1D**, 3> &eff) {
        for (size_t i = 0; i < den.size(); ++i) {
            *den[i] = static_cast<TH1D*>(denominator[i]->Clone());
            *num[i] = static_cast<TH1D*>(numerator[i]->Clone());
            (*den[i])->SetDirectory(nullptr);
            (*num[i])->SetDirectory(nullptr);
            if ((*den[i])->GetSumw2N() == 0) (*den[i])->Sumw2();
            if ((*num[i])->GetSumw2N() == 0) (*num[i])->Sumw2();
            const std::string name = numerator[i]->GetName();
            *eff[i] = BuildAcceptanceHistogram(*num[i], *den[i], "h_acc_" + name.substr(7));
        }
    }
};

// RDF owns the parallel histogram filling and merging. Book every group before
// Store() accesses any result, so all groups share a single input event loop.
inline BookedCounts BookCounts(ROOT::RDF::RNode denominator, ROOT::RDF::RNode numerator,
                               const std::string &column, const std::vector<double> &edges,
                               const std::string &tag, const std::string &index = "") {
    ValidateEdges(edges);
    BookedCounts out;
    const std::array<std::string, 3> species = {"both", "matter", "antimatter"};
    for (size_t i = 0; i < species.size(); ++i) {
        auto den = denominator;
        auto num = numerator;
        if (i != 0) {
            const std::string cut = i == 1 ? "__acc_is_matter" : "!__acc_is_matter";
            den = den.Filter(cut, species[i]);
            num = num.Filter(cut, species[i]);
        }
        const std::string suffix = tag + ((i == 0 && !index.empty()) ? "" : "_" + species[i]) + index;
        const std::string denName = "h_evsel_" + suffix;
        const std::string numName = "h_reco_" + suffix;
        const std::string axis = column == "__acc_ct" ? "ct" : "pt";
        const std::string denTitle = "evsel " + axis + ";" + axis + ";counts";
        const std::string numTitle = "reco " + axis + ";" + axis + ";counts";
        const int nbins = static_cast<int>(edges.size()) - 1;
        out.denominator[i] = den.Histo1D<double>({denName.c_str(), denTitle.c_str(), nbins, edges.data()}, column);
        out.numerator[i] = num.Histo1D<double>({numName.c_str(), numTitle.c_str(), nbins, edges.data()}, column);
    }
    return out;
}

} // namespace detail

// Public interface is unchanged. "genPtCol" is the outer coordinate:
// fAbsGenPt for pt/pt_ct/cen_pt; fGenDecRad for rad_ct.
// Result fields named *_per_pt also hold rad_ct results for compatibility.
//
// Common denominator: optional two-body AND evsel AND reconstructed MC collision.
// Common numerator:   optional two-body AND reco AND basicSel.
// Event flags are NOT additionally required in the numerator (existing policy).
// basicSel includes configured candidate cuts (including dynamic ITS when enabled).
// Topology cuts apply only to the pt and cen_pt spectrum numerator.
// Matter/antimatter uses the sign of genMatterCol, not the outer coordinate.
// Ratio errors remain ROOT's binomial "B"; callers retain their unity fallback.
inline AcceptanceResult ComputeAcceptanceFlexible(
    ROOT::RDF::RNode rdf,
    const std::vector<double> &ptBins1D,
    const std::vector<double> &ctBins1D,
    const std::vector<std::vector<double>> &ctBinsPerPt,
    const std::vector<double> &centBins1D,
    const std::vector<std::vector<double>> &ptBinsPerCent,
    const std::string &basicSel = "",
    const std::vector<std::string> &topologyselection = {},
    const std::vector<std::vector<std::string>> &topologySelectionPerCent = {},
    const bool selTwoBody = true,
    const std::string &centVar = "fCentralityFT0C",
    const std::string &evselCol = "fIsSurvEvSel",
    const std::string &recoCol = "fIsReco",
    const std::string &genPtCol = "fAbsGenPt",
    const std::string &genCtCol = "fGenCt",
    const std::string &genMatterCol = "fGenPt",
    const bool constrainDenominatorToOuterBin = true)
{
    const bool ptOnly = !ptBins1D.empty() && ctBins1D.empty() && ctBinsPerPt.empty() &&
                        centBins1D.empty() && ptBinsPerCent.empty();
    const bool ctSingle = ptBins1D.empty() && !ctBins1D.empty() && ctBinsPerPt.empty() &&
                          centBins1D.empty() && ptBinsPerCent.empty();
    const bool outerCt = !ptBins1D.empty() && ctBins1D.empty() &&
                         ctBinsPerPt.size() == ptBins1D.size() - 1 && !ctBinsPerPt.empty() &&
                         centBins1D.empty() && ptBinsPerCent.empty();
    const bool cenPt = ptBins1D.empty() && ctBins1D.empty() && ctBinsPerPt.empty() &&
                       !centBins1D.empty() && !ptBinsPerCent.empty() &&
                       ptBinsPerCent.size() == centBins1D.size() - 1;
    if (!ptOnly && !ctSingle && !outerCt && !cenPt) {
        throw std::runtime_error("ComputeAcceptanceFlexible: unsupported combination of binning arguments");
    }
    for (const auto &column : {genPtCol, genCtCol, genMatterCol}) {
        if (!HasColumn(rdf, column))
            throw std::runtime_error("ComputeAcceptanceFlexible: missing column '" + column + "'");
    }
    if (selTwoBody && !HasColumn(rdf, "fIsTwoBodyDecay"))
        throw std::runtime_error("ComputeAcceptanceFlexible: missing column 'fIsTwoBodyDecay'");
    if (cenPt && !HasColumn(rdf, centVar))
        throw std::runtime_error("ComputeAcceptanceFlexible: missing centrality column '" + centVar + "'");
    if (ptOnly || outerCt) detail::ValidateEdges(ptBins1D);
    if (ctSingle) detail::ValidateEdges(ctBins1D);
    if (cenPt) detail::ValidateEdges(centBins1D);
    if (!topologyselection.empty() && !ptBins1D.empty() &&
        topologyselection.size() != ptBins1D.size() - 1)
        throw std::runtime_error("ComputeAcceptanceFlexible: topologyselection size must match outer bins");
    if (cenPt && !topologySelectionPerCent.empty()) {
        if (topologySelectionPerCent.size() != ptBinsPerCent.size())
            throw std::runtime_error("ComputeAcceptanceFlexible: topologySelectionPerCent size must match centrality bins");
        for (size_t ic = 0; ic < ptBinsPerCent.size(); ++ic) {
            detail::ValidateEdges(ptBinsPerCent[ic]);
            if (topologySelectionPerCent[ic].size() != ptBinsPerCent[ic].size() - 1)
                throw std::runtime_error("ComputeAcceptanceFlexible: topology cuts must match each centrality's pt bins");
        }
    }

    const std::string twoBody = selTwoBody ? "(fIsTwoBodyDecay > 0)" : "true";
    const std::string denominatorCut = twoBody + " && " + detail::FlagCut(rdf, evselCol) +
                                       " && " + detail::FlagCut(rdf, "fIsRecoMCCollision");
    const std::string numeratorCut = twoBody + " && " + detail::FlagCut(rdf, recoCol) +
                                     " && (" + (basicSel.empty() ? "true" : basicSel) + ")";
    auto ready = rdf.Define("__acc_outer", "static_cast<double>(" + genPtCol + ")")
                    .Define("__acc_ct", "static_cast<double>(" + genCtCol + ")")
                    .Define("__acc_is_matter", genMatterCol + " > 0.0");
    ROOT::RDF::RNode denominator = ready.Filter(denominatorCut, "acceptance denominator: two-body + event flags");
    ROOT::RDF::RNode numerator = ready.Filter(numeratorCut, "acceptance numerator: two-body + reco + candidate cuts");

    // Spectrum topology thresholds are selected using generated pt (existing
    // convention). They never restrict the generated denominator.
    auto applyTopology = [](ROOT::RDF::RNode node, const std::vector<double> &edges,
                            const std::vector<std::string> &cuts) -> ROOT::RDF::RNode {
        if (cuts.empty()) return node;
        std::string expression;
        for (size_t ip = 0; ip + 1 < edges.size(); ++ip) {
            if (ip) expression += " || ";
            expression += "(" + detail::RangeCut("__acc_outer", edges[ip], edges[ip + 1]) +
                          " && (" + (cuts[ip].empty() ? "true" : cuts[ip]) + "))";
        }
        return node.Filter(expression, "acceptance numerator: topology by generated pt");
    };

    AcceptanceResult res;
    std::vector<detail::BookedCounts> booked;
    if (ptOnly) {
        // pt: DEN = common denominator; NUM = common numerator + pt topology.
        // Both histograms use generated pt, including underflow/overflow.
        booked.push_back(detail::BookCounts(denominator, applyTopology(numerator, ptBins1D, topologyselection),
                                            "__acc_outer", ptBins1D, "pt"));
    } else if (ctSingle) {
        // ct_single: DEN = common denominator; NUM = common numerator.
        // Both histograms use generated ct. No outer-bin cut is imposed here.
        booked.push_back(detail::BookCounts(denominator, numerator, "__acc_ct", ctBins1D, "ct"));
    } else if (outerCt) {
        // pt_ct:  outer = generated pt, with per-pt generated-ct edges.
        // rad_ct: outer = generated decay radius, with per-rad generated-ct edges.
        // NUM always requires the generated outer bin.
        // DEN requires that bin only when constrainDenominatorToOuterBin=true.
        // Releasing it retains the generated ct bin, and all other DEN cuts.
        for (size_t i = 0; i < ctBinsPerPt.size(); ++i) {
            auto den = constrainDenominatorToOuterBin
                ? detail::InBin(denominator, "__acc_outer", ptBins1D[i], ptBins1D[i + 1])
                : denominator;
            auto num = detail::InBin(numerator, "__acc_outer", ptBins1D[i], ptBins1D[i + 1]);
            booked.push_back(detail::BookCounts(den, num, "__acc_ct", ctBinsPerPt[i],
                                                "ct_ptbin", "_" + std::to_string(i)));
        }
    } else if (cenPt) {
        // cen_pt (bdt_spectrum/topology_spectrum):
        // DEN = common denominator + centrality interval.
        // NUM = common numerator + same centrality interval + optional pt topology.
        // Both histograms use generated pt, with edges specific to each centrality.
        denominator = denominator.Define("__acc_cent", "static_cast<double>(" + centVar + ")");
        numerator = numerator.Define("__acc_cent", "static_cast<double>(" + centVar + ")");
        for (size_t ic = 0; ic < ptBinsPerCent.size(); ++ic) {
            auto den = detail::InBin(denominator, "__acc_cent", centBins1D[ic], centBins1D[ic + 1]);
            auto num = detail::InBin(numerator, "__acc_cent", centBins1D[ic], centBins1D[ic + 1]);
            if (!topologySelectionPerCent.empty())
                num = applyTopology(num, ptBinsPerCent[ic], topologySelectionPerCent[ic]);
            booked.push_back(detail::BookCounts(den, num, "__acc_outer", ptBinsPerCent[ic],
                                                "pt_centbin", "_" + std::to_string(ic)));
        }
    }

    // Every action is booked before this point; the first Store triggers one loop.
    if (ptOnly) {
        booked.front().Store({&res.evsel_pt_both, &res.evsel_pt_matter, &res.evsel_pt_antimatter},
                             {&res.reco_pt_both, &res.reco_pt_matter, &res.reco_pt_antimatter},
                             {&res.acc_pt_both, &res.acc_pt_matter, &res.acc_pt_antimatter});
    } else if (ctSingle) {
        booked.front().Store({&res.evsel_ct_both, &res.evsel_ct_matter, &res.evsel_ct_antimatter},
                             {&res.reco_ct_both, &res.reco_ct_matter, &res.reco_ct_antimatter},
                             {&res.acc_ct_both, &res.acc_ct_matter, &res.acc_ct_antimatter});
    } else {
        const std::array<std::vector<TH1D*>*, 3> den = outerCt
            ? std::array<std::vector<TH1D*>*, 3>{&res.evsel_ct_per_pt, &res.evsel_ct_per_pt_matter, &res.evsel_ct_per_pt_antimatter}
            : std::array<std::vector<TH1D*>*, 3>{&res.evsel_pt_per_cent, &res.evsel_pt_per_cent_matter, &res.evsel_pt_per_cent_antimatter};
        const std::array<std::vector<TH1D*>*, 3> num = outerCt
            ? std::array<std::vector<TH1D*>*, 3>{&res.reco_ct_per_pt, &res.reco_ct_per_pt_matter, &res.reco_ct_per_pt_antimatter}
            : std::array<std::vector<TH1D*>*, 3>{&res.reco_pt_per_cent, &res.reco_pt_per_cent_matter, &res.reco_pt_per_cent_antimatter};
        const std::array<std::vector<TH1D*>*, 3> eff = outerCt
            ? std::array<std::vector<TH1D*>*, 3>{&res.acc_ct_per_pt, &res.acc_ct_per_pt_matter, &res.acc_ct_per_pt_antimatter}
            : std::array<std::vector<TH1D*>*, 3>{&res.acc_pt_per_cent, &res.acc_pt_per_cent_matter, &res.acc_pt_per_cent_antimatter};
        for (size_t j = 0; j < den.size(); ++j) {
            den[j]->resize(booked.size());
            num[j]->resize(booked.size());
            eff[j]->resize(booked.size());
        }
        for (size_t i = 0; i < booked.size(); ++i)
            booked[i].Store({&(*den[0])[i], &(*den[1])[i], &(*den[2])[i]},
                            {&(*num[0])[i], &(*num[1])[i], &(*num[2])[i]},
                            {&(*eff[0])[i], &(*eff[1])[i], &(*eff[2])[i]});
    }
    return res;
}

inline AcceptanceResult ComputeAcceptance(ROOT::RDataFrame &rdf,
                                          const std::vector<double> &ptBins,
                                          const std::vector<double> &ctBins)
{
    return ComputeAcceptanceFlexible(rdf, ptBins, ctBins, {}, {}, {});
}

} // namespace AcceptanceHelper

#endif // ACCEPTANCE_HELPER_H
