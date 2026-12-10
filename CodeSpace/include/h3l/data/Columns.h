#pragma once

#include "h3l/core/RootTypes.h"
#include "h3l/data/ColumnAliases.h"

namespace GeneralHelper {

inline unsigned int CountITSHits(unsigned long long packed){
    unsigned int n = 0;
    for(int i=0;i<7;i++){
        unsigned int val = (unsigned int)((packed >> (4*i)) & 0xFULL);
        if(val > 0) ++n;
    }
    return n;
}

inline double AvgITSClusterSize(unsigned long long packed){
    unsigned int n = 0;
    unsigned int sum = 0;
    for(int i=0;i<7;i++){
        unsigned int val = (unsigned int)((packed >> (4*i)) & 0xFULL);
        if(val > 0){ sum += val; ++n; }
    }
    if(n == 0) return 0.0;
    return static_cast<double>(sum)/static_cast<double>(n);
}

template <typename RDFType>
inline auto CorrectAndConvertRDF(RDFType rdf, bool calibrate_he3_pt = false, bool isMC = false, bool isH4l = false)
{
    // We'll create sequential temporaries to avoid assigning different RInterface types
    auto out0 = AddCanonicalColumnAliases(rdf);

    // fFlags
    // Define fHePIDHypo / fPiPIDHypo unconditionally (assumes fFlags exists in input)
    auto out1 = out0.Define("fHePIDHypo", "(int)(fFlags >> 4)")
                    .Define("fPiPIDHypo", "(int)(fFlags & 0xF)");
    auto cols1 = out1.GetColumnNames();

    // calibrate he3 pt
    // Define fPtHe3 unconditionally: if calibrate_he3_pt is false we just define it as the original column
    std::string fPtExpr = "fPtHe3";
    if (calibrate_he3_pt) {
        fPtExpr = R"RAW(((fHePIDHypo==6) ? (fPtHe3 + (-0.1286 - 0.1269 * fPtHe3 + 0.06 * fPtHe3*fPtHe3)) : (fPtHe3 + 2.98019e-02 + 7.66100e-01 * exp(-1.31641e+00 * fPtHe3)))) )RAW";
    }
    auto out2 = out1.Redefine("fPtHe3", fPtExpr);
    auto cols2 = out2.GetColumnNames();

    // 3He momentum & energies
    auto out3 = out2.Define("fPxHe3", "fPtHe3 * cos(fPhiHe3)")
                    .Define("fPyHe3", "fPtHe3 * sin(fPhiHe3)")
                    .Define("fPzHe3", "fPtHe3 * sinh(fEtaHe3)")
                    .Define("fPHe3",  "fPtHe3 * cosh(fEtaHe3)")
                    .Define("fEnHe3", "sqrt(fPHe3*fPHe3 + 2.8083916*2.8083916)")
                    .Define("fEnHe4", "sqrt(fPHe3*fPHe3 + 3.7273794*3.7273794)");

    // pion momentum & energy
    auto out4 = out3.Define("fPxPi", "fPtPi * cos(fPhiPi)")
                    .Define("fPyPi", "fPtPi * sin(fPhiPi)")
                    .Define("fPzPi", "fPtPi * sinh(fEtaPi)")
                    .Define("fPPi",  "fPtPi * cosh(fEtaPi)")
                    .Define("fEnPi", "sqrt(fPPi*fPPi + 0.139570*0.139570)");

    // hypertriton kinematics
    auto out5 = out4.Define("fPx", "fPxHe3 + fPxPi")
                    .Define("fPy", "fPyHe3 + fPyPi")
                    .Define("fPz", "fPzHe3 + fPzPi")
                    .Define("fP",  "sqrt(fPx*fPx + fPy*fPy + fPz*fPz)")
                    .Define("fEn", "fEnHe3 + fEnPi")
                    .Define("fEn4", "fEnHe4 + fEnPi");

    // derived momentum variables
    auto out6 = out5.Define("fPt", "sqrt(fPx*fPx + fPy*fPy)")
                    .Define("fEta", "acosh(fP / fPt)")
                    .Define("fCosLambda", "fPt / fP")
                    .Define("fCosLambdaHe", "fPtHe3 / fPHe3");

    // decay lengths, ct
    decltype(out6) out7 = out6;
    if (!isH4l) {
        out7 = out6.Define("fDecLen", "sqrt(fXDecVtx*fXDecVtx + fYDecVtx*fYDecVtx + fZDecVtx*fZDecVtx)")
                   .Define("fCt", "fDecLen * 2.99131 / fP");
    } else {
        out7 = out6.Define("fDecLen", "sqrt(fXDecVtx*fXDecVtx + fYDecVtx*fYDecVtx + fZDecVtx*fZDecVtx)")
                   .Define("fCt", "fDecLen * 3.922 / fP");
    }

    // Detector-centered radius; flight length, ct and pointing remain PV-relative.
    auto out8 = out7.Define("fDecRad", "std::hypot(static_cast<double>(fXDecVtx) + fXPrimVtx, static_cast<double>(fYDecVtx) + fYPrimVtx)")
                    .Define("fCosPA", "(fPx * fXDecVtx + fPy * fYDecVtx + fPz * fZDecVtx) / (fP * fDecLen)")
                    .Define("fMassH3L", "sqrt(fEn*fEn - fP*fP)")
                    .Define("fMassH4L", "sqrt(fEn4*fEn4 - fP*fP)");

    // simple signed momenta
    auto out9 = out8.Define("fTPCSignMomHe3", "fTPCmomHe * (-1 + 2*fIsMatter)")
                    .Define("fGloSignMomHe3", "fPHe3 / 2. * (-1 + 2*fIsMatter)");

    // if MC add generator-level derived vars
    // Choose expressions at runtime so we can define columns unconditionally and avoid type-assign issues
    std::string genDecRadExpr = "0";
    std::string genDecLenExpr = "0";
    std::string genPzExpr = "0";
    std::string genPExpr = "0";
    std::string absGenPtExpr = "0";
    std::string genCtExpr = "0";
    if (isMC) {
        genDecRadExpr = "std::hypot(static_cast<double>(fGenXDecVtx) + fXPrimVtx, static_cast<double>(fGenYDecVtx) + fYPrimVtx)";
        genDecLenExpr = "sqrt(fGenXDecVtx*fGenXDecVtx + fGenYDecVtx*fGenYDecVtx + fGenZDecVtx*fGenZDecVtx)";
        genPzExpr = "fGenPt * sinh(fGenEta)";
        genPExpr = "sqrt(fGenPt*fGenPt + fGenPz*fGenPz)";
        absGenPtExpr = "abs(fGenPt)";
        double factor = (!isH4l) ? 2.99131 : 3.922;
        genCtExpr = std::string("fGenDecLen * ") + std::to_string(factor) + " / fGenP";
    }
    auto out10 = out9.Define("fGenDecRad", genDecRadExpr)
                    .Define("fGenDecLen", genDecLenExpr)
                    .Define("fGenPz", genPzExpr)
                    .Define("fGenP", genPExpr)
                    .Define("fAbsGenPt", absGenPtExpr)
                    .Define("fGenCt", genCtExpr);

    // ITS cluster columns: pick expressions depending on whether packed ITS columns exist
    auto cols10 = out10.GetColumnNames();
    bool hasITS = (std::find(cols10.begin(), cols10.end(), std::string("fITSclusterSizesHe")) != cols10.end() &&
                   std::find(cols10.begin(), cols10.end(), std::string("fITSclusterSizesPi")) != cols10.end());
    std::string avgHeExpr = hasITS ? std::string("GeneralHelper::AvgITSClusterSize(fITSclusterSizesHe)") : std::string("0");
    std::string nHeExpr = hasITS ? std::string("GeneralHelper::CountITSHits(fITSclusterSizesHe)") : std::string("0");
    std::string avgPiExpr = hasITS ? std::string("GeneralHelper::AvgITSClusterSize(fITSclusterSizesPi)") : std::string("0");
    std::string nPiExpr = hasITS ? std::string("GeneralHelper::CountITSHits(fITSclusterSizesPi)") : std::string("0");
    std::string avgCosExpr = hasITS ? std::string("fAvgClusterSizeHe * fCosLambdaHe") : std::string("0");

    auto out11 = out10.Define("fAvgClusterSizeHe", avgHeExpr)
                     .Define("nITSHitsHe", nHeExpr)
                     .Define("fAvgClusterSizePi", avgPiExpr)
                     .Define("nITSHitsPi", nPiExpr)
                     .Define("fAvgClSizeCosLambda", avgCosExpr);

    std::string itsNSigmaExpr = hasITS
        ? std::string("Physics::He3PID::ITSNsigma(fAvgClSizeCosLambda, fPHe3)")
        : std::string("999.0");
    auto out11b = out11.Define("fNSigmaITSHe3", itsNSigmaExpr)
                       .Define("fNSigmaITSHe", "fNSigmaITSHe3");

    bool hasPsi = (std::find(cols10.begin(), cols10.end(), std::string("fPsiFT0C")) != cols10.end());
    std::string phiExpr = hasPsi ? std::string("atan2(fPy, fPx)") : std::string("0");
    std::string v2Expr = hasPsi ? std::string("cos(2*(fPhi - fPsiFT0C))") : std::string("0");
    auto out12 = out11b.Define("fPhi", phiExpr)
                      .Define("fV2", v2Expr);

    return out12;
}

} // namespace GeneralHelper
