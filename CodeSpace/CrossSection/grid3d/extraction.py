"""One 3-D cell: Python BDT, ROOT working point and ROOT DSCB likelihood."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import uproot

from ..geometry import FLAGS
from ..likelihood import M, exposure
from .layout import CODE, digest, save
from .prepare import TREES


def frame(path, kind):
    with uproot.open(path) as root:
        return pd.DataFrame(dict(root[TREES[kind]].arrays(library="np")))


def train(layout, c, cfg):
    from hipe4ml.tree_handler import TreeHandler
    from h3l_toolkit.training.selection import SelectionMixin
    from h3l_toolkit.training.fitting import FittingMixin
    from h3l_toolkit.training.optimization import OptimizationMixin
    from h3l_toolkit.training.qa import TrainingQAMixin

    class Trainer(SelectionMixin, FittingMixin, OptimizationMixin, TrainingQAMixin):
        pass

    t = Trainer()
    opt = cfg["training"]
    for k in (
        "random_state",
        "make_training_qa",
        "qa_plot_bins",
        "period_weight_mode",
        "use_calibrated_tpc_nsigma",
    ):
        setattr(t, k, opt[k])
    t.QA_dir = layout.trainqa
    t.models_dir = layout.models
    t.WP_dir = layout.wp
    t.training_failures = []
    t.score_efficiency_files = []
    key = c["key"]
    dpath = layout.sample(c, "data")
    data = frame(dpath, "data")
    mc = frame(layout.sample(c, "mc"), "mc")
    lo, hi = opt["side_band_edges"]
    d, m = TreeHandler(), TreeHandler()
    d.set_data_frame(data.loc[(data.fMassH3L < lo) | (data.fMassH3L > hi)].copy())
    m.set_data_frame(mc.loc[(mc.fMassH3L > lo) & (mc.fMassH3L < hi)].copy())
    if (len(d), len(m)) != (c["sideband_data"], c["signal_window_mc"]):
        raise ValueError("Training occupancy changed")
    m, d = t._balance_and_prepare(
        m, d, opt["training_variables"], opt["bkg_fraction_max"]
    )
    model = t._train_and_save_model_per_bin(m, d, key, key, opt)
    if model is None or t.training_failures:
        raise ValueError("; ".join(t.training_failures) or "Training failed")
    data["model_output"] = np.asarray(
        model.predict(data, output_margin=True), dtype="float32"
    )
    if not np.isfinite(data.model_output).all():
        raise ValueError("Nonfinite data scores")
    tmp = dpath.with_suffix(".scoring.tmp")
    arrays = {k: data[k].to_numpy() for k in data}
    with uproot.recreate(tmp) as root:
        root.mktree(TREES["data"], {k: a.dtype for k, a in arrays.items()}).extend(
            arrays
        )
    tmp.replace(dpath)


def backend():
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gInterpreter.AddIncludePath(str(CODE / "include"))
    ROOT.gInterpreter.AddIncludePath(str(CODE))
    ROOT.gInterpreter.AddIncludePath(
        str(Path(os.environ["CONDA_PREFIX"]) / "include")
        if "CONDA_PREFIX" in os.environ
        else str(Path(ROOT.__file__).parent)
    )
    if not hasattr(ROOT, "Grid3D"):
        src = CODE / "src/cpp/working_point"
        for p in [
            src / (n + ".cxx") for n in ("Configuration", "Input", "MassFit", "ScanQA")
        ] + [Path(__file__).with_name("CellFit.h")]:
            if not ROOT.gInterpreter.Declare(f'#include "{p}"'):
                raise RuntimeError(f"Cannot build {p.name}")
    return ROOT


def working_point(layout, c, cfg, R):
    key = c["key"]
    curve = layout.wp / f"score_efficiency_array_{key}.txt"
    a = R.Grid3D.workingPoint(
        json.dumps(dict(cfg["wp"], out_dir=str(layout.wpqa))),
        json.dumps(cfg["mass"]),
        str(layout.sample(c, "data")),
        str(layout.sample(c, "mc")),
        str(curve),
        str(layout.wp / f"WP_{key}.root"),
        key,
        [c[k] for k in ("radius_lo", "radius_hi", "pt_lo", "pt_hi", "ct_lo", "ct_hi")],
    )
    score, eff, sig = map(float, a)
    if not np.isfinite([score, eff, sig]).all() or not 0 < eff <= 1 or sig <= 0:
        raise ValueError("No valid ROOT working point")
    return dict(score=float(f"{score:.6g}"), wp_eff=eff, wp_significance=sig)


def measure(layout, c, cfg, R, wp):
    key = c["key"]
    m = cfg["mass"]
    o = R.GeneralHelper.MassFitConfig()
    o.massMin = m["mass_min"]
    o.massMax = m["mass_max"]
    o.sigmaRangeMcToData = m["sigma_range_mc_to_data"]
    o.nBinsMcFrame = m["mass_nbins_mc"]
    o.nBinsDataFrame = m["mass_nbins_data"]
    o.useBinnedDataFit = m["mass_fit_use_binned_data"]
    o.prefitSidebands = m["mass_fit_prefit_sidebands"]
    o.sidebandExclusionSigma = m["mass_fit_sideband_exclusion_sigma"]
    data = frame(layout.sample(c, "data"), "data")
    mc = frame(layout.sample(c, "mc"), "mc")
    dm = data.loc[data.model_output > wp["score"], "fMassH3L"]
    lo, hi = cfg["training"]["side_band_edges"]
    mm = mc.loc[(mc.fMassH3L > lo) & (mc.fMassH3L < hi), "fMassH3L"]
    fit = R.GeneralHelper.FitMassSpectrum(
        dm.to_numpy(float).tolist(),
        mm.to_numpy(float).tolist(),
        o,
        cfg["fit"].get("bkg_fit_func", "pol2"),
        cfg["fit"].get("signal_fit_func", "dscb"),
    )
    diag = json.loads(str(fit.fitDiagnosticsJson))
    val = float(fit.signal)
    err = float(fit.signalErr)
    if (
        not np.isfinite([val, err, fit.chi2Data]).all()
        or min(val, err) <= 0
        or fit.chi2Data < 0
        or not all(diag[k]["reliable"] for k in ("mc", "data"))
    ):
        raise ValueError("DSCB final-fit QA rejected")
    can = R.TCanvas("fit3d", "", 1000, 450)
    can.Divide(2, 1)
    for i, f in enumerate([fit.frameMc, fit.frame]):
        can.cd(i + 1)
        f.SetTitle(
            ("MC DSCB" if i == 0 else "Data DSCB + background")
            + f" | R {c['radius_lo']:g}-{c['radius_hi']:g}, pT {c['pt_lo']:g}-{c['pt_hi']:g}, ct {c['ct_lo']:g}-{c['ct_hi']:g}"
        )
        f.Draw()
    label = R.TLatex()
    label.SetNDC()
    label.SetTextSize(0.038)
    label.DrawLatex(0.43, 0.83, f"N_{{raw}} = {val:.1f} #pm {err:.1f}")
    can.SaveAs(str(layout.mass / (key + ".pdf")))
    can.Close()
    return dict(
        raw=val,
        raw_err=err,
        chi2_ndf=float(fit.chi2Data),
        significance=float(fit.significance),
        data_fit_reliable=True,
        mc_fit_reliable=True,
        post_data=int(dm.between(o.massMin, o.massMax).sum()),
    )


def post_wp_mc(layout, c, cfg, wp, *, replay_data=True):
    """Apply this reconstructed cell's frozen model and threshold to its MC rows."""
    from hipe4ml.model_handler import ModelHandler

    path = layout.models / f"Model_BDT_{c['key']}.pkl"
    mdl = ModelHandler()
    mdl.load_model_handler(str(path))
    if replay_data:
        d = frame(layout.sample(c, "data"), "data").iloc[:300]
        if not np.allclose(
            mdl.predict(d, output_margin=True), d.model_output, atol=1e-5
        ):
            raise ValueError("Data score replay mismatch")
    m = frame(layout.sample(c, "mc"), "mc")
    p = cfg["mass"]
    m = m.loc[
        m[FLAGS].astype(bool).all(axis=1)
        & m.fMassH3L.between(p["mass_min"], p["mass_max"])
    ]
    pre = len(m)
    m = m.loc[mdl.predict(m, output_margin=True) > wp["score"]]
    if m.empty:
        raise ValueError("Empty post-WP response")
    return m, pre, digest(path)


def response(layout, c, cfg, wp):
    m, pre, model_sha = post_wp_mc(layout, c, cfg, wp)
    s = cfg["scan"]
    q = (m.fGenPt.to_numpy() < 0).astype(int)
    pt, eta, r, ct = [
        m[x].to_numpy(float) for x in ("fAbsGenPt", "fGenEta", "fGenDecRad", "fGenCt")
    ]
    if not np.array_equal(q == 0, m.fIsMatter.astype(bool)) or not np.all(
        np.isfinite(ct)
        & (ct >= 0)
        & (abs(np.arcsinh(pt * np.sinh(eta) / np.hypot(pt, M))) < s["gen_abs_y_max"])
    ):
        raise ValueError("Truth charge, ct or rapidity outside support")
    period = (
        m.fPeriodIndex.to_numpy(int) if "fPeriodIndex" in m else np.zeros(len(m), int)
    )
    if (
        "fPeriodIndex" not in m
        and len(cfg["run"]["periods"]) > 1
        or np.any((period < 0) | (period >= len(cfg["run"]["periods"])))
    ):
        raise ValueError("Unknown MC period")
    with np.load(s["hazard"]) as h:
        optical = exposure(h, q, pt, eta, r)
    np.savez_compressed(layout.transport(c), ct=ct, h=optical, period=period)
    return dict(
        pre_mc=pre, post_mc=len(m), replay_eff=len(m) / pre, model_sha256=model_sha
    )
