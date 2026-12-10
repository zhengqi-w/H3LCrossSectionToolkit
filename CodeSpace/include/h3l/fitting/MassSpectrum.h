#pragma once

#include "h3l/config/Json.h"
#include "h3l/core/RootTypes.h"
#include "h3l/fitting/MassFitReliability.h"
#include <TNamed.h>

namespace GeneralHelper {

struct MassFitConfig {
    double massMin{2.96};
    double massMax{3.04};
    std::vector<double> sigmaRangeMcToData{1.0, 1.5};
    int nBinsMcFrame{80};
    int nBinsDataFrame{40};
    bool useBinnedDataFit{false};
    bool prefitSidebands{true};
    double sidebandExclusionSigma{4.0};
};

struct MassFitResult {
    double signal{0.0};
    double signalErr{0.0};
    double significance{0.0};
    double significanceErr{0.0};
    double meanData{0.0};
    double meanDataErr{0.0};
    double sigmaData{0.0};
    double sigmaDataErr{0.0};
    double sigmaMc{0.0};
    double sigmaMcErr{0.0};
    double chi2Data{0.0};
    double chi2Mc{0.0};
    int ndfData{0};
    int ndfMc{0};
    std::unique_ptr<RooPlot> frame;
    std::unique_ptr<RooPlot> frameMc;
    std::shared_ptr<RooRealVar> massAxis;
    std::shared_ptr<RooFitResult> fitResultData;
    std::shared_ptr<RooFitResult> fitResultMc;
    std::shared_ptr<RooFitResult> fitResultSideband;
    std::string fitDiagnosticsJson;
};


inline MassFitResult FitMassSpectrum(const std::vector<double> &dataMass,
                                     const std::vector<double> &mcMass,
                                     const MassFitConfig &cfg,
                                     const std::string &bkgFuncRaw,
                                     const std::string &sigFuncRaw) {
    auto normalize = [](std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });
        return s;
    };
    std::string sigFunc = normalize(sigFuncRaw);
    if (sigFunc == "gauss" || sigFunc == "gaussian") sigFunc = "gaus";
    if (sigFunc == "dcb" || sigFunc == "crystalball" || sigFunc == "crystal_ball") sigFunc = "dscb";
    const std::string bkgFunc = normalize(bkgFuncRaw);

    const double sigmaScaleMin = cfg.sigmaRangeMcToData.empty() ? 1.0 : cfg.sigmaRangeMcToData.front();
    const double sigmaScaleMax = cfg.sigmaRangeMcToData.size() < 2 ? 1.5 : cfg.sigmaRangeMcToData[1];
    const int nBinsMcFrame = std::max(1, cfg.nBinsMcFrame);
    const int nBinsDataFrame = std::max(1, cfg.nBinsDataFrame);

    RooRealVar mass("m", "Mass(H3l)", cfg.massMin, cfg.massMax, "GeV/c^{2}");
    RooDataSet data("data", "data", RooArgSet(mass));
    auto hDataFit = std::make_unique<TH1D>("hDataFit_FitMassSpectrum", "hDataFit_FitMassSpectrum",
                                           nBinsDataFrame, cfg.massMin, cfg.massMax);
    hDataFit->SetDirectory(nullptr);
    int dataCounts = 0;
    for (double v : dataMass) {
        if (v < cfg.massMin || v > cfg.massMax) continue;
        mass.setVal(v);
        data.add(RooArgSet(mass));
        hDataFit->Fill(v);
        ++dataCounts;
    }
    RooDataHist dataHist("dataHist", "dataHist", RooArgList(mass), hDataFit.get());

    RooDataSet mc("mc", "mc", RooArgSet(mass));
    for (double v : mcMass) {
        if (v < cfg.massMin || v > cfg.massMax) continue;
        mass.setVal(v);
        mc.add(RooArgSet(mass));
    }

    RooRealVar muMc("muMc", "muMc", 2.991, 2.97, 3.01);
    RooRealVar sigmaMcVar("sigmaMc", "sigmaMc", 1.5e-3, 1.1e-3, 2.1e-3);
    RooRealVar a1McVar("a1Mc", "a1Mc", 1.5, 0.1, 10.0);
    RooRealVar a2McVar("a2Mc", "a2Mc", 1.5, 0.1, 10.0);
    RooRealVar n1McVar("n1Mc", "n1Mc", 5.0, 0.5, 30.0);
    RooRealVar n2McVar("n2Mc", "n2Mc", 5.0, 0.5, 30.0);
    RooAbsPdf *signalPdfMc = nullptr;
    if (sigFunc == "gaus") {
        signalPdfMc = new RooGaussian("sigMc", "sigMc", mass, muMc, sigmaMcVar);
    } else {
        signalPdfMc = new RooCrystalBall("sigMc", "sigMc", mass, muMc, sigmaMcVar, a1McVar, n1McVar, a2McVar, n2McVar);
    }

    std::unique_ptr<RooAbsPdf> signalOwnerMc(signalPdfMc);
    if (data.numEntries() == 0 || mc.numEntries() == 0) {
        throw MassFitNumericalError("Mass fit requires nonempty data and MC in the configured mass range");
    }
    const auto mcFit = RunReliableMassFit(*signalPdfMc, mc, "mc",
        [&](bool recover) -> std::unique_ptr<RooFitResult> {
            if (!recover) return std::unique_ptr<RooFitResult>{signalPdfMc->fitTo(mc,
                RooFit::Range(2.97, 3.01), RooFit::Save(true), RooFit::PrintLevel(-1))};
            return std::unique_ptr<RooFitResult>{signalPdfMc->fitTo(mc, RooFit::Range(2.97, 3.01),
                RooFit::Save(true), RooFit::PrintLevel(-1), RooFit::Offset(true),
                RooFit::Minimizer("Minuit2", "Migrad"), RooFit::Strategy(2), RooFit::Hesse(true))};
        }, [&]() -> std::unique_ptr<RooAbsReal> {
            return std::unique_ptr<RooAbsReal>{signalPdfMc->createNLL(mc,
                RooFit::Range(2.97, 3.01), RooFit::Offset(false))};
        });
    if (sigFunc != "gauss") {
        a1McVar.setConstant(); a2McVar.setConstant(); n1McVar.setConstant(); n2McVar.setConstant();
    }
    const double sigmaMc = sigmaMcVar.getVal();
    const double sigmaErrMc = sigmaMcVar.getError();
    const double muMcVal = muMc.getVal();
    const double muErrMc = muMc.getError();
    double a1Mc = 0.0, a1ErrMc = 0.0, n1Mc = 0.0, n1ErrMc = 0.0, a2Mc = 0.0, a2ErrMc = 0.0, n2Mc = 0.0, n2ErrMc = 0.0;
    if (sigFunc != "gaus") {
        a1Mc = a1McVar.getVal();
        a1ErrMc = a1McVar.getError();
        n1Mc = n1McVar.getVal();
        n1ErrMc = n1McVar.getError();
        a2Mc = a2McVar.getVal();
        a2ErrMc = a2McVar.getError();
        n2Mc = n2McVar.getVal();
        n2ErrMc = n2McVar.getError();
    }
    const int nMcFloatParams = ((sigFunc == "gaus") ? 2 : 6);
    const int ndfMc = std::max(1, nBinsMcFrame - nMcFloatParams);
    double chi2OverNdfMc = 0.0;

    RooRealVar mu("mu", "mu", 2.991, 2.985, 2.992);
    RooRealVar sigma("sigma", "sigma", sigmaMc, 1.1e-3, 3e-3);
    RooAbsPdf *signalPdf = nullptr;
    if (sigFunc == "gaus") {
        signalPdf = new RooGaussian("sig", "sig", mass, mu, sigma);
    } else {
        signalPdf = new RooCrystalBall("sig", "sig", mass, mu, sigma, a1McVar, n1McVar, a2McVar, n2McVar);
    }
    std::unique_ptr<RooAbsPdf> signalOwner(signalPdf);
    sigma.setRange(sigmaScaleMin * sigmaMc, sigmaScaleMax * sigmaMc);

    RooAbsPdf *bkg = nullptr;
    RooRealVar c0("c0", "c0", 0.0, -0.8, 0.8);
    RooRealVar c1("c1", "c1", 0.0, -0.8, 0.8);
    RooRealVar c2("c2", "c2", 0.0, -0.8, 0.8);
    RooRealVar c3("c3", "c3", 0.0, -0.8, 0.8);
    const std::unordered_map<std::string, int> bkgOrders = {
        {"expo", 0},
        {"pol1", 1},
        {"pol2", 2},
        {"pol3", 3},
        {"pol4", 4}
    };
    const int bkgOrder = [&]() {
        auto it = bkgOrders.find(bkgFunc);
        if (it != bkgOrders.end()) {
            return it->second;
        }
        std::cerr << "[FitMassSpectrum] Unknown bkg function '" << bkgFunc
                  << "', fallback to pol2\n";
        return 2;
    }();
    if (bkgOrder == 0) {
        bkg = new RooExponential("bkg", "bkg", mass, c0);
    } else {
        RooArgList coeffs;
        coeffs.add(c0);
        if (bkgOrder >= 2) coeffs.add(c1);
        if (bkgOrder >= 3) coeffs.add(c2);
        if (bkgOrder >= 4) coeffs.add(c3);
        bkg = new RooChebychev("bkg", "bkg", mass, coeffs);
    }

    std::unique_ptr<RooAbsPdf> backgroundOwner(bkg);

    const double nSigInit = std::max(1.0, 0.7 * static_cast<double>(dataCounts));
    const double nSigMax = std::max(150.0, 3.0 * static_cast<double>(dataCounts));
    const double nBkgInit = std::max(1.0, 0.3 * static_cast<double>(dataCounts));
    const double nBkgMax = std::max(50.0, 1.0 * static_cast<double>(dataCounts));
    RooRealVar nSig("nSig", "nSig", nSigInit, 0.0, nSigMax);
    RooRealVar nBkg("nBkg", "nBkg", nBkgInit, 0.0, nBkgMax);
    RooAddPdf model("model", "total_pdf", RooArgList(*signalPdf, *bkg), RooArgList(nSig, nBkg));
    RooAbsData &dataForFit = cfg.useBinnedDataFit ? static_cast<RooAbsData &>(dataHist)
                                                  : static_cast<RooAbsData &>(data);

    const double sideHalfWidth = std::max(3.0, cfg.sidebandExclusionSigma) * sigmaScaleMax * sigmaMc;
    const double sideLoMax = std::clamp(muMcVal - sideHalfWidth, cfg.massMin, cfg.massMax);
    const double sideHiMin = std::clamp(muMcVal + sideHalfWidth, cfg.massMin, cfg.massMax);
    ReliableMassFitResult sidebandFit;
    if (cfg.prefitSidebands && sideLoMax > cfg.massMin && sideHiMin < cfg.massMax) {
        mass.setRange("fit_side_lo", cfg.massMin, sideLoMax);
        mass.setRange("fit_side_hi", sideHiMin, cfg.massMax);
        sidebandFit = RunReliableMassFit(*bkg, dataForFit, "sideband",
            [&](bool recover) -> std::unique_ptr<RooFitResult> {
                if (!recover) return std::unique_ptr<RooFitResult>{bkg->fitTo(dataForFit,
                    RooFit::Range("fit_side_lo,fit_side_hi"), RooFit::Save(true), RooFit::PrintLevel(-1))};
                return std::unique_ptr<RooFitResult>{bkg->fitTo(dataForFit,
                    RooFit::Range("fit_side_lo,fit_side_hi"), RooFit::Save(true), RooFit::PrintLevel(-1),
                    RooFit::Offset(true), RooFit::Minimizer("Minuit2", "Migrad"),
                    RooFit::Strategy(2), RooFit::Hesse(true))};
            }, [&]() -> std::unique_ptr<RooAbsReal> {
                return std::unique_ptr<RooAbsReal>{bkg->createNLL(dataForFit,
                    RooFit::Range("fit_side_lo,fit_side_hi"), RooFit::Offset(false))};
            }, true);
    }

    const auto dataFit = RunReliableMassFit(model, dataForFit, "data",
        [&](bool recover) -> std::unique_ptr<RooFitResult> {
            if (!recover) return std::unique_ptr<RooFitResult>{model.fitTo(dataForFit,
                RooFit::Extended(true), RooFit::Save(true), RooFit::Strategy(1), RooFit::PrintLevel(-1))};
            return std::unique_ptr<RooFitResult>{model.fitTo(dataForFit, RooFit::Extended(true),
                RooFit::Save(true), RooFit::Offset(true), RooFit::Minimizer("Minuit2", "Migrad"),
                RooFit::Strategy(2), RooFit::Hesse(true), RooFit::PrintLevel(-1))};
        }, [&]() -> std::unique_ptr<RooAbsReal> {
            return std::unique_ptr<RooAbsReal>{model.createNLL(dataForFit,
                RooFit::Extended(true), RooFit::Offset(false))};
        });
    const Json fitDiagnostics{{"mc", mcFit.diagnostics}, {"sideband", sidebandFit.diagnostics},
                              {"data", dataFit.diagnostics}};

    const double muData = mu.getVal();
    const double muErrData = mu.getError();
    const double sigmaData = sigma.getVal();
    const double sigmaErrData = sigma.getError();

    const double windowMin = muData - 3.0 * sigmaData;
    const double windowMax = muData + 3.0 * sigmaData;
    mass.setRange("sigWindow", windowMin, windowMax);
    std::unique_ptr<RooAbsReal> sigIntegral(signalPdf->createIntegral(mass, RooFit::NormSet(mass), RooFit::Range("sigWindow")));
    std::unique_ptr<RooAbsReal> bkgIntegral(bkg->createIntegral(mass, RooFit::NormSet(mass), RooFit::Range("sigWindow")));
    const double sigFrac = sigIntegral ? sigIntegral->getVal() : 0.0;
    const double bkgFrac = bkgIntegral ? bkgIntegral->getVal() : 0.0;
    const double signalValue = nSig.getVal();
    const double signalValueErr = nSig.getError();
    const double bkgValue = nBkg.getVal();
    const double bkgValueErr = nBkg.getError();
    const double signalCounts3s = signalValue * sigFrac;
    const double signalCounts3sErr = signalValueErr * sigFrac;
    const double bkgCounts3s = bkgValue * bkgFrac;
    const double bkgCounts3sErr = bkgValueErr * bkgFrac;

    double significance = 0.0;
    double significanceErr = 0.0;
    bool validSignificance = bkgCounts3s + signalCounts3s > 0.0;
    if (validSignificance) {
        significance = signalCounts3s / std::sqrt(signalCounts3s + bkgCounts3s);
        const double sumSB = signalCounts3s + bkgCounts3s;
        const double sumSB32 = sumSB * std::sqrt(sumSB);
        const double dSdSig = (signalCounts3s + 2.0 * bkgCounts3s) / (2.0 * sumSB32);
        const double dBdSig = -signalCounts3s / (2.0 * sumSB32);
        significanceErr = std::sqrt(std::pow(dSdSig * signalCounts3sErr, 2) + std::pow(dBdSig * bkgCounts3sErr, 2));
    }

    const int nBkgFloatParams = (bkgOrder == 0) ? 1 : bkgOrder;
    const int nDataFloatParams = nBkgFloatParams + 2 + 2; // bkg shape + mean/sigma + extended yields
    const int ndfData = std::max(1, nBinsDataFrame - nDataFloatParams);
    double chi2OverNdfData = 0.0;

    std::unique_ptr<RooPlot> frame;
    std::unique_ptr<RooPlot> frameMc;
    std::shared_ptr<RooRealVar> massHolder = std::make_shared<RooRealVar>(mass);

    frameMc.reset(massHolder->frame(nBinsMcFrame));
    mc.plotOn(frameMc.get(), RooFit::Name("mc"));
    signalPdfMc->plotOn(frameMc.get(), RooFit::LineColor(kRed), RooFit::LineStyle(kDashed), RooFit::Name("sig_fit_mc"));
    chi2OverNdfMc = frameMc->chiSquare("sig_fit_mc", "mc", nMcFloatParams);
    auto textMC = std::make_unique<TPaveText>(0.6, 0.43, 0.9, 0.85, "NDC");
    textMC->SetBorderSize(0);
    textMC->SetFillStyle(0);
    textMC->SetTextAlign(12);
    textMC->AddText(Form("MC Fit Parameters:"));
    textMC->AddText(Form(" #mu = %.3f #pm %.3f MeV/c^{2}", muMcVal * 1e3, muErrMc * 1e3));
    textMC->AddText(Form(" #sigma = %.3f #pm %.3f MeV/c^{2}", sigmaMc * 1e3, sigmaErrMc * 1e3));
    if (sigFunc != "gaus") {
        textMC->AddText(Form(" #alpha_{l} = %.3f #pm %.3f", a1Mc, a1ErrMc));
        textMC->AddText(Form(" n_{l} = %.3f #pm %.3f", n1Mc, n1ErrMc));
        textMC->AddText(Form(" #alpha_{r} = %.3f #pm %.3f", a2Mc, a2ErrMc));
        textMC->AddText(Form(" n_{r} = %.3f #pm %.3f", n2Mc, n2ErrMc));
    }
    textMC->AddText(Form(" #chi^{2}/NDF = %.2f(NDF:%d)", chi2OverNdfMc , ndfMc));
    frameMc->addObject(textMC.release());

    frame.reset(massHolder->frame(nBinsDataFrame));
    if (cfg.useBinnedDataFit) {
        dataHist.plotOn(frame.get(), RooFit::Name("data"));
    } else {
        data.plotOn(frame.get(), RooFit::Name("data"));
    }
    model.plotOn(frame.get(), RooFit::Name("total"));
    model.plotOn(frame.get(), RooFit::Components(*bkg), RooFit::LineStyle(kDashed), RooFit::LineColor(kRed + 1), RooFit::Name("bkg"));
    model.plotOn(frame.get(), RooFit::Components(*signalPdf), RooFit::LineStyle(kDotted), RooFit::LineColor(kGreen + 2), RooFit::Name("sig"));
    chi2OverNdfData = frame->chiSquare("total", "data", nDataFloatParams);
    auto textData = std::make_unique<TPaveText>(0.58,0.36,0.88,0.88, "NDC");
    textData->SetBorderSize(0);
    textData->SetFillStyle(0);
    textData->SetTextAlign(12);
    textData->AddText(Form("Data Fit Parameters:"));
    textData->AddText(Form(" S = %.1f #pm %.1f", signalValue, signalValueErr));
    textData->AddText(Form(" B = %.1f #pm %.1f", bkgValue, bkgValueErr));
    if (validSignificance) {
        textData->AddText(Form(" S/#sqrt{S+B} (3#sigma) = %.2f #pm %.2f", significance, significanceErr));
    } else {
        textData->AddText(" Significance = N/A");
    }
    textData->AddText(Form(" #mu = %.3f #pm %.3f MeV/c^{2}", muData * 1e3, muErrData * 1e3));
    textData->AddText(Form(" #sigma = %.3f #pm %.3f MeV/c^{2}", sigmaData * 1e3, sigmaErrData * 1e3));
    textData->AddText(cfg.useBinnedDataFit ? " fit: binned extended ML" : " fit: unbinned extended ML");
    textData->AddText(Form(" #chi^{2}/NDF = %.2f(NDF:%d)", chi2OverNdfData , ndfData));
    frame->addObject(textData.release());
    // RooPlot clones and the normal ROOT writer preserve these numerical audit
    // records. The diagnostic object does not paint or change the fit canvas.
    frame->addObject(new TNamed("h3l_mass_fit_diagnostics", fitDiagnostics.dump().c_str()));
    frameMc->addObject(new TNamed("h3l_mass_fit_diagnostics", fitDiagnostics.dump().c_str()));

    MassFitResult out;
    out.signal = signalValue;
    out.signalErr = signalValueErr;
    out.significance = significance;
    out.significanceErr = significanceErr;
    out.meanData = muData;
    out.meanDataErr = muErrData;
    out.sigmaData = sigmaData;
    out.sigmaDataErr = sigmaErrData;
    out.sigmaMc = sigmaMc;
    out.sigmaMcErr = sigmaErrMc;
    out.chi2Data = chi2OverNdfData;
    out.chi2Mc = chi2OverNdfMc;
    out.ndfData = ndfData;
    out.ndfMc = ndfMc;
    out.frame = std::move(frame);
    out.frameMc = std::move(frameMc);
    out.massAxis = std::move(massHolder);
    out.fitResultData = dataFit.result;
    out.fitResultMc = mcFit.result;
    out.fitResultSideband = sidebandFit.result;
    out.fitDiagnosticsJson = fitDiagnostics.dump();

    return out;
}

} // namespace GeneralHelper
