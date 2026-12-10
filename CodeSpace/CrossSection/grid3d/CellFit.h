#pragma once
#include <h3l/fitting/MassSpectrum.h>
#include <h3l/working_point/WorkingPoint.h>

namespace Grid3D {
inline std::vector<double> workingPoint(const std::string &spec, const std::string &params,
    const std::string &data, const std::string &mc, const std::string &curve,
    const std::string &file, const std::string &key, const std::vector<double> &edges) {
    WpConfiguration opt(json{{"common", {{"parameters",json::parse(params)}}}},json::parse(spec),"rad_pt_ct");
    BinContext cell;
    cell.hasRad=cell.hasPt=cell.hasCt=true;
    cell.radmin=edges.at(0); cell.radmax=edges.at(1); cell.ptmin=edges.at(2); cell.ptmax=edges.at(3);
    cell.ctmin=edges.at(4); cell.ctmax=edges.at(5); cell.label=key;
    cell.desc=Form("R %.2g-%.2g cm, pT %.2g-%.2g GeV/c, ct %.2g-%.2g cm",
                   cell.radmin,cell.radmax,cell.ptmin,cell.ptmax,cell.ctmin,cell.ctmax);
    std::vector<double> scores,effs; read_score_eff_file(curve,scores,effs);
    if(scores.empty()) throw std::runtime_error("Missing score-efficiency curve");
    TFile result(file.c_str(),"RECREATE"); if(result.IsZombie()) throw std::runtime_error("Cannot create WP file");
    auto *fits=result.mkdir("Fits"), *graphs=result.mkdir("Graphs");
    WpMassModel model(opt); FitWpMcSignal(opt,model,true,mc,key,result,fits);
    ROOT::RDataFrame df("O2hypcands",data);
    const auto events=ReadWpScoreEvents(df); WpScanResult scan(scores); WpScoreSample sample(model,opt.mass_nbins);
    FitWpScoreScan(opt,model,sample,scan,events,scores,effs,key,false,0.,fits);
    const auto best=ScanAndWriteWpQA(opt,cell,model,scan,events,scores,effs,false,0.,result,fits,graphs,key);
    return {best.bestScore,best.bestEff,best.bestSig};
}
}
