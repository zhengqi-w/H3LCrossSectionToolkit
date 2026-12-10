"""Read-only material calibration and support audit against the pre-BDT reconstructed cells."""

import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import uproot

from .direct_axes import MATERIAL
from .direct_response import frozen_grid, replay
from .direct_scan import MIN_NEFF, ONE, archive, jackknife, ratio, read_templates
from .direct_slope import fit_log_slope
from .direct_templates import BLOCKS, FACTORS, require
from .geometry import sha
from .material_pool import TARGET, neff


def compare_tables(path, reference):
    """Ignore absolute file paths and zip metadata, never ignore unsupported bins."""
    with np.load(path,allow_pickle=False) as a, np.load(reference,allow_pickle=False) as b:
        keys = ("schema","factors","pt","radius","atom_group","counts","endpoint_entries",
                "planning_target","chunks","cohort","manifest_sha256")
        checks = {k:np.array_equal(a[k],b[k]) for k in keys}
        checks["weighted_file_digests"] = ([i["sha256"] for i in json.loads(str(a["files"]))] ==
                                           [i["sha256"] for i in json.loads(str(b["files"]))])
        for k in ("ct_split","production","surviving","absorption_audit"):
            checks[k] = a[k].shape==b[k].shape and np.allclose(a[k],b[k],rtol=2e-12,atol=1e-12)
        return {k:bool(v) for k,v in checks.items()}


def audit(templates, base, output, reference=None, reference_audit=None):
    p,e,layout = read_templates(templates,with_layout=True)
    require(layout["grid"] is MATERIAL, "Require hyperdir_material_v1")
    require(output.resolve()!=base.resolve() and base.resolve() not in output.resolve().parents,
            "Audit directory must be outside the frozen run")
    lay,cfg,_,active = frozen_grid(base)
    grid_hash, run_hash = sha(lay.work/"grid_status.csv"), sha(lay.pre/"run.json")
    output.mkdir(parents=True,exist_ok=False)
    qp = layout["qp"]
    g = np.arange(len(qp))
    moments = e.sum(axis=3)
    tr = ratio(p,e,qp=qp)
    inj = ratio(p,e,1,2,qp=qp)
    valid = np.isfinite(tr)
    smooth,Hneg = fit_log_slope(tr,moments[:,:,0],valid)
    samples = []
    for b in range(BLOCKS):
        deleted = ratio(p,e,omit=b,threshold=1,qp=qp)
        keep = np.arange(BLOCKS)!=b
        samples.append(fit_log_slope(deleted,e[:,:,0][:,:,keep].sum(axis=2),valid)[1])
    Hse = jackknife(samples)
    table = pd.DataFrame(layout["table"])
    table.to_csv(output/"truth_mapping.csv",index=False)
    groups = table.drop_duplicates("group").sort_values("group").copy()
    groups.loc[groups.pooling!="half_ct",["ct_half","ct_split_cm"]] = np.nan
    groups = groups[["group","charge","pt_lo","pt_hi","group_r_lo","group_r_hi","pooling","ct_half",
                     "ct_split_cm","min_train_group_neff","min_train_group_entries","group_meets_planning_target"]]
    groups["H"],groups["H_jk_se"],groups["inner"] = -Hneg,Hse,layout["inner"]
    groups.to_csv(output/"H_table.csv",index=False,na_rep="")
    occ = []
    outside = []
    for cell in active.to_dict("records"):
        b,_ = replay(lay,cfg,cell,MATERIAL)
        occ.append(np.bincount(layout["mapping"][b[b>=0]],minlength=len(qp)))
        outside.append(int((b<0).sum()))
    occ, outside = np.array(occ),np.array(outside)
    bad = {k:occ @ (~np.isfinite(v)).T + outside[:,None] for k,v in (
        ("direct",tr),("log_slope",smooth),("holdout",inj))}
    require(np.array_equal(occ.sum(axis=1)+outside,active.pre_mc.to_numpy()),"Lost pre-BDT reco rows")
    support = pd.DataFrame(dict(cell_id=np.repeat(active.cell_id,len(FACTORS)),factor=np.tile(FACTORS,len(occ)),
                                reco_mc=np.repeat(active.pre_mc,len(FACTORS)),
                                **{k+"_missing_rows":v.ravel() for k,v in bad.items()}))
    support.to_csv(output/"reco_support.csv",index=False)
    d = dict(factors=FACTORS, group=g, cell_id=active.cell_id.to_numpy(), endpoint_neff=neff(moments),
             production_neff=neff(p.sum(axis=3)), raw_train=tr, log_slope_train=smooth, raw_injection=inj,
             H=-Hneg,H_jk_se=Hse, reco_occupancy=occ, outside=outside)
    archive(output/"calibration.npz",d,dict(factors=["f"],group=["group"],cell_id=["cell"],
            endpoint_neff=["f","fold","group"],production_neff=["f","fold","q_pt"],raw_train=["f","group"],
            log_slope_train=["f","group"],raw_injection=["f","group"],H=["group"],H_jk_se=["group"],
            reco_occupancy=["cell","group"],outside=["cell"]))
    with np.load(templates,allow_pickle=False) as z:
        inputs = pd.DataFrame(json.loads(str(z["files"])))
        inputs.insert(0,"factor",FACTORS)
        for i,k in enumerate(("entries","accepted_primaries","two_body","outside_truth_R")):
            inputs[k] = z["counts"][:,i]
        a = layout["audit"]
        inputs["absorbed"],inputs["inner_absorbed"],inputs["min_abs_R_cm"] = a[:,0].astype(int),a[:,1].astype(int),a[:,2]
        inputs.to_csv(output/"inputs.csv",index=False)
    report = dict(schema=MATERIAL.schema, templates=str(templates.resolve()), templates_sha256=sha(templates),
                  python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,uproot=uproot.__version__,
                  executable=sys.executable, grid_sha256=grid_hash, run_sha256=run_hash, inner_zero=False,
                  code_sha256={k:sha(Path(__file__).with_name(k)) for k in
                               ("direct_templates.py","direct_axes.py","material_pool.py","direct_response.py",
                                "direct_scan.py","direct_slope.py","material_audit.py")},
                  factors=FACTORS.tolist(),total_entries=int(inputs.entries.sum()),inner_absorbed=int(inputs.inner_absorbed.sum()),
                  min_abs_R_cm=float(inputs.min_abs_R_cm.min()) if np.isfinite(inputs.min_abs_R_cm.min()) else None,
                  atomic_truth_bins=MATERIAL.size,effective_groups=len(qp),support_target=TARGET,hard_min_neff=MIN_NEFF,
                  groups_by_pooling=groups.pooling.value_counts().to_dict(),
                  below_planning_target=int((~groups.group_meets_planning_target).sum()),
                  finite_H=int(np.isfinite(Hneg).sum()),occupied_truth_groups=int((occ.sum(axis=0)>0).sum()),
                  checked_cells=len(active),reco_rows=int(active.pre_mc.sum()),outside_rows=int(outside.sum()),
                  unsupported_cell_factor_pairs={k:int((v>0).sum()) for k,v in bad.items()},
                  unsupported_factors={k:FACTORS[(v>0).any(axis=0)].tolist() for k,v in bad.items()},
                  mapping_sha256=hashlib.sha256(layout["mapping"].astype("<i8").tobytes()).hexdigest(),
                  **{k:layout[k] for k in ("manifest_sha256","cohort","chunks_sha256","pin_allowed")})
    if reference is not None:
        report["reference_checks"] = compare_tables(templates,reference)
    if reference_audit is not None:
        with np.load(reference_audit/"calibration.npz",allow_pickle=False) as r:
            report["reference_calibration_checks"] = {
                k:bool(v.shape==r[k].shape and (np.array_equal(v,r[k]) if v.dtype.kind in "iu" else
                       np.allclose(v,r[k],rtol=2e-12,atol=1e-12,equal_nan=True))) for k,v in d.items()}
    (output/"audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2))
    if any(report["unsupported_factors"].values()) or not all(report.get("reference_checks",{}).values()) or \
            not all(report.get("reference_calibration_checks",{}).values()):
        raise SystemExit("Support or cross-platform mismatch; audit retained")
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("templates","base","output"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--reference",type=Path,help="optional material template from the other platform")
    ap.add_argument("--reference-audit",type=Path,help="optional other-platform folder with calibration.npz")
    audit(**vars(ap.parse_args()))
