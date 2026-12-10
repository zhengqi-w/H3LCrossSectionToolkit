"""Independent 3D training/WP/mass-fit pipeline using the native H3L backend."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import yaml

from .geometry import EXTRA, FLAGS, edges, expand_grid, geometries, load_config, read_yaml, sha


def planned_cells(cfg):
    for i,cell in geometries(cfg):
        yield dict(shard=f'radius_{i:02d}',**cell)


def make_native(cfg, grid, toolkit):
    n=dict(cfg.get("native",{})); tr=dict(n.pop("training",{}))
    if set(n)-{"working_point","fit","common"}: raise ValueError("Unsupported native override")
    if set(n.get("common",{}))-{"path","parameters"}: raise ValueError("Unsupported common override")
    if set(n.get("common",{}).get("path",{}))-{"event_signal_loss_file","mc_file_for_absorption","spectrum_file"}:
        raise ValueError("Cannot override dataset or output routing")
    forbidden={"mc_pt_bin_var","target_pt_ranges","target_ct_ranges","use_training_overrides","skip_existing_training_outputs"}
    if forbidden.intersection(tr): raise ValueError("Unsafe training routing override")
    tr.update(extra_vars_save_mc=list(dict.fromkeys(tr.get("extra_vars_save_mc",[])+EXTRA)),mc_pt_bin_var="fPt",
              use_training_overrides=False,skip_existing_training_outputs=False)
    lo,hi=cfg["scan"]["centrality"]
    return dict(extends=str(toolkit/"configs/runs/pt_ct.yaml"),run=dict(mode="pt_ct",periods=cfg["run"]["periods"],
                matter=cfg["run"]["charge"],split_matter_antimatter=True,systematics=False),
                datasets={p:cfg["datasets"][p] for p in cfg["run"]["periods"]},
                binning={k:grid[k] for k in ("pt_bins","ct_bins_by_pt")},
                selection=dict(basic=f"fCentralityFT0C >= {lo:g} && fCentralityFT0C < {hi:g}",
                    radius=dict(zip(("min","max"),grid["radius"])),its_nsigma=5,mc_require_two_body=True,
                    dynamic_its_cluster_selection={"enable":False}),training=tr,**n)


def checked(cmd,env,path):
    print("+",*map(str,cmd),"log:",path,flush=True)
    with path.open("w") as log:
        result=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"Exit {result.returncode}: {path}\n"+path.read_text(errors="replace")[-2400:])


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=["plan","fit","extract","run","scan","audit"])
    ap.add_argument("config",type=Path)
    ap.add_argument("--work",type=Path,required=True)
    ap.add_argument("--toolkit",type=Path,default=Path(__file__).resolve().parents[1],
                    help="Defaults to the embedded CodeSpace")
    ap.add_argument("--charge",choices=["both","matter","antimatter"])
    ap.add_argument("--periods",nargs="+")
    args=ap.parse_args()
    if not args.toolkit: ap.error("Set --toolkit or H3L_TOOLKIT_ROOT")
    root=Path(args.toolkit).resolve(); base=args.work.resolve()
    toolkit_cli=root/"scripts/runtime/h3l.py"
    if not toolkit_cli.is_file(): raise FileNotFoundError(toolkit_cli)
    cfg=load_config(args.config,args.charge,args.periods)
    if args.action in ('run','scan') and sha(cfg["scan"]["hazard"])!=cfg["scan"]["hazard_sha256"]: raise ValueError("HyperDir hazard SHA mismatch")
    for p in cfg["run"]["periods"]:
        for key in ("data_path","mc_path","analysisresults_path"):
            if not Path(cfg["datasets"][p][key]).is_file(): raise FileNotFoundError(cfg["datasets"][p][key])
    base.mkdir(parents=True,exist_ok=True)
    manifest=base/"cross_section_config.json"
    if manifest.exists() and json.loads(manifest.read_text())!=cfg: raise ValueError("Use a new --work for changed settings")
    manifest.write_text(json.dumps(cfg,indent=2))
    occupancy=base/'training_occupancy.json'
    if args.action in ('fit','run') and occupancy.exists():
        missing=json.loads(occupancy.read_text())['missing_class']
        if missing:
            raise ValueError(f'{missing} configured cells lack a training class. No fallback models; see training_occupancy.csv')
    grid=list(planned_cells(cfg))
    with (base/'grid_manifest.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(grid[0]))
        writer.writeheader();writer.writerows(grid)
    for k,g in enumerate(cfg["grid"]):
        shard=base/f"radius_{k:02d}"
        shard.mkdir(exist_ok=True)
        env=dict(os.environ,H3L_TOOLKIT_ROOT=str(root),H3L_WORK_ROOT=str(shard),
                 PYTHON_EXECUTABLE=sys.executable,MPLBACKEND="Agg")
        native=shard/"native.yaml"
        body=yaml.safe_dump(make_native(cfg,g,root),sort_keys=False)
        if native.exists() and body!=native.read_text(): raise ValueError(f"Changed backend config: {native}")
        native.write_text(body)
        cli=[sys.executable,str(toolkit_cli)]
        if args.action in ("scan","audit","extract"): continue
        done=shard/"production/manifest.json"
        if args.action in ("run","fit") and done.exists():
            state=json.loads(done.read_text())
            if state.get("exit_code")!=0 or state.get("dry_run") is not False: raise RuntimeError(f"Failed record: {done}; use a fresh work dir")
            continue
        checked(cli+["preflight",str(native),"--stage","all","--check-paths"],env,shard/"preflight.log")
        if not (shard/"dry").exists():
            checked(cli+["run",str(native),"--stage","all","--dry-run","--run-dir",str(shard/"dry")],env,shard/"dry.log")
        if args.action in ("run","fit"):
            checked(cli+["run",str(native),"--stage","all","--run-dir",str(shard/"production")],env,shard/"production.log")
    if args.action=="audit":
        from .occupancy import audit
        audit(cfg,base,root)
    elif args.action!="plan":
        from .yields import extract
        extract(cfg,base)
        if args.action in ("run","scan"):
            from .response import run_scan
            run_scan(cfg,base)


if __name__=="__main__":
    main()
