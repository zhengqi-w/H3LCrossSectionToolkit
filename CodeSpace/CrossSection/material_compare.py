"""Blind paired comparison on identical reco-cell injections, in both directions."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .direct_axes import COARSE
from .direct_method_checks import numbers, recovery
from .direct_scan import FACTORS, INJECT, ONE, contrast, jackknife, surface
from .direct_templates import require
from .geometry import sha

NEAR = (.25, .5, .75, 1., 1.25, 1.5)


def load_run(path):
    with np.load(path/"folded.npz", allow_pickle=False) as fold:
        a = {k:fold[k] for k in ("factors","tau_ps","tau_ref_ps","cell_id","group","fit_yield_stat","asimov_1x",
                                 "pt_lo","pt_hi","radius_lo","radius_hi","ct_lo","ct_hi","mu","var")}
    with np.load(path/"scan.npz", allow_pickle=False) as fit:
        require(np.array_equal(fit["cell_id"],a["cell_id"]) and np.array_equal(fit["factors"],FACTORS),
                "Folded and injection axes differ")
        a.update({k:fit[k] for k in ("injected_y","expected_profile_minus_1x_jk")})
    return a


def assess(c, m):
    for k in ("factors","tau_ps","tau_ref_ps","cell_id","group","fit_yield_stat","pt_lo","pt_hi",
              "radius_lo","radius_hi","ct_lo","ct_hi"):
        require(np.array_equal(c[k],m[k]),"Incompatible frozen "+k)
    require(np.array_equal(c["factors"],FACTORS), "Not the discrete transport grid")
    tau = c["tau_ps"]
    t = list(tau).index(c["tau_ref_ps"])
    names = ("coarse","material")
    models = (c,m)
    gains, cases = {}, {}
    # Both models see exactly the same independent pseudo-yield vector in
    # each comparison. Repeat with the other injection grid to expose circularity.
    for source, truth in zip(names,models):
        results = {}
        errors = [[],[]]
        for f in INJECT:
            pseudo = truth["injected_y"][list(FACTORS).index(f)]
            pair = {}
            for i,(name,model) in enumerate(zip(names,models)):
                z,_ = surface(model["mu"],model["var"],pseudo,c["fit_yield_stat"],c["group"])
                rec = recovery(z,tau,t,f)
                pair[name] = rec
                if f in NEAR and rec["status"] == "complete" and len(rec["tied_best_f"]) == 1:
                    errors[i].append(abs(rec["f_error"]))
            results[f"{f:g}"] = pair
        means = [float(np.mean(e)) if len(e)==len(NEAR) else None for e in errors]
        gain = None if None in means else means[0]-means[1]
        gains[source] = gain
        cases[source] = dict(injections=results, near_MAE=dict(zip(names,means)), coarse_minus_material_MAE=gain)
    # Same frozen nominal support/exposure is necessary for an expected comparison.
    ok = np.isfinite(c["asimov_1x"]) & np.isfinite(m["asimov_1x"])
    require(np.allclose(c["asimov_1x"][ok],m["asimov_1x"][ok],rtol=1e-10,atol=1e-10),
            "Mismatch of common nominal Asimov")
    ev = np.where(ok,c["asimov_1x"],np.nan)
    expected = {k:numbers(contrast(surface(a["mu"],a["var"],ev,c["fit_yield_stat"],c["group"])[0]))
                for k,a in zip(names,models)}
    expected["material_minus_coarse_jk_se"] = numbers(jackknife(
        m["expected_profile_minus_1x_jk"] - c["expected_profile_minus_1x_jk"]))
    if None in gains.values() or not np.all(ok):
        status = "inconclusive_missing_support_or_ties"
    else:
        signs = np.sign(list(gains.values()))
        status = ("unchanged" if np.all(signs==0) else "improved_both" if np.all(signs>0)
                  else "worse_both" if np.all(signs<0) else "no_consistent_improvement")
    return dict(status=status, criterion="near-grid mean absolute f recovery error; descriptive single split",
                near_factors=list(NEAR), factors=FACTORS.tolist(), shared_holdout_by_grid=cases,
                expected_profile_minus_1x=expected)


def compare(coarse, coarse_templates, material, output):
    a,b = (json.loads((p/"summary.json").read_text()) for p in (coarse,material))
    require(a.get("truth_grid","coarse")=="coarse" and b["truth_grid"]=="material" and
            a.get("estimator","direct")==b["estimator"] and
            all(a[k]==b[k] for k in ("grid_sha256","run_sha256","holdout","tau_reference_ps")),
            "Require like estimators, frozen cells, lifetime and production folds")
    require(sha(coarse_templates)==a["templates_sha256"], "Wrong coarse template file")
    with np.load(coarse_templates,allow_pickle=False) as z:
        require(str(z["schema"])==COARSE.schema and str(z["cohort"])==b["cohort"] and
                str(z["manifest_sha256"])==b["manifest_sha256"] and
                hashlib.sha256(z["chunks"].tobytes()).hexdigest()==b["chunks_sha256"],
                "Different transport sources, primary cohort or chunk folds")
    report = assess(load_run(coarse), load_run(material))
    report.update(coarse_templates_sha256=a["templates_sha256"],material_templates_sha256=b["templates_sha256"],
                  grid_sha256=b["grid_sha256"],cohort=b["cohort"],estimator=b["estimator"],
                  inner_zero=b["inner_zero"], comparison="grid_plus_inner_constraint" if b["inner_zero"] else "grid_only")
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
    print(report["status"], output, flush=True)
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("coarse","coarse-templates","material","output"):
        ap.add_argument("--"+key,type=Path,required=True)
    compare(**vars(ap.parse_args()))
