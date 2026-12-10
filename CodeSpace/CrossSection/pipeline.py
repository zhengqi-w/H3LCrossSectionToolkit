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

FLAGS = ["fIsReco", "fIsTwoBodyDecay", "fIsSurvEvSel", "fIsRecoMCCollision"]
EXTRA = ["fCentralityFT0C", "fPt", "fDecRad", "fCt", "fMassH3L", "fIsMatter",
         "fAbsGenPt", "fGenPt", "fGenEta", "fGenCt", "fGenDecRad", "fAvgClusterSizeHe",
         "fNSigmaITSHe3", *FLAGS]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def edges(seq):
    if not isinstance(seq, list) or len(seq)<2 or not all(math.isfinite(x) for x in seq) or not all(a<b for a,b in zip(seq,seq[1:])):
        raise ValueError(f"Invalid edges: {seq}")
    return seq


def expand_grid(grid, folder, charge):
    if isinstance(grid,list):
        return grid
    if set(grid)=={'pt_edges','ct_edges_by_pt','radius_edges'}:
        p,r=(edges(grid[k]) for k in ('pt_edges','radius_edges'))
        ct=[edges(e) for e in grid['ct_edges_by_pt']]
        if len(ct)!=len(p)-1: raise ValueError("One ct axis per pT group required")
        return [dict(radius=[a,b],pt_bins=p,ct_bins_by_pt=ct) for a,b in zip(r,r[1:])]
    if set(grid)=={'pt_edges','ct_edges','radius_edges'}:
        p,c,r=(edges(grid[k]) for k in ('pt_edges','ct_edges','radius_edges'))
        return [dict(radius=[a,b],pt_bins=p,ct_bins_by_pt=[c for _ in p[1:]]) for a,b in zip(r,r[1:])]
    if set(grid)!={'cells_csv'}:
        raise ValueError('Supply pt_edges, ct_edges, radius_edges or a cells_csv')
    with (folder/grid['cells_csv']).open() as f:
        table=list(csv.DictReader(f))
    bands={}
    for item in table:
        if 'charge' in item and item['charge']!=charge: continue
        cols=[float(item[k]) for k in ('radius_lo','radius_hi','pt_lo','pt_hi','ct_lo','ct_hi')]
        bands.setdefault(tuple(cols[:4]),[]).append(tuple(cols[4:]))
    result=[]
    for (rl,rh,pl,ph),ct in sorted(bands.items()):
        intervals=sorted(ct)
        chain=[]
        for a,b in intervals:
            edges([a,b])
            if chain and a<chain[-1]: raise ValueError('Overlapping or duplicated ct cells')
            if chain and a!=chain[-1]:
                result.append(dict(radius=[rl,rh],pt_bins=[pl,ph],ct_bins_by_pt=[chain]))
                chain=[]
            if not chain: chain=[a]
            chain.append(b)
        result.append(dict(radius=[rl,rh],pt_bins=[pl,ph],ct_bins_by_pt=[chain]))
    return result


def planned_cells(cfg):
    for i,g in enumerate(cfg['grid']):
        for j,(pl,ph) in enumerate(zip(g['pt_bins'],g['pt_bins'][1:])):
            c=g['ct_bins_by_pt'][j]
            for cl,ch in zip(c,c[1:]):
                yield dict(shard=f'radius_{i:02d}',radius_lo=g['radius'][0],radius_hi=g['radius'][1],
                           pt_lo=pl,pt_hi=ph,ct_lo=cl,ct_hi=ch,label=f'pt_{pl:g}_{ph:g}_ct_{cl:g}_{ch:g}')


def read_yaml(path, seen=()):
    path=path.resolve()
    if path in seen: raise ValueError("Configuration inheritance cycle")
    raw=os.path.expandvars(path.read_text())
    if "${" in raw:
        raise ValueError("Unset configuration environment variable: "+str(re.findall(r'\$\{[^}]+\}',raw)))
    cfg=yaml.safe_load(raw)
    parent=cfg.pop('extends',None)
    if parent:
        base=read_yaml(path.parent/parent,(*seen,path))
        def merge(a,b):
            for key,x in b.items():
                if isinstance(x,dict) and isinstance(a.get(key),dict): merge(a[key],x)
                else: a[key]=x
        merge(base,cfg)
        return base
    return cfg


def load_config(path, charge=None, periods=None):
    cfg=read_yaml(path)
    run=cfg["run"]
    if charge: run["charge"]=charge
    if periods: run["periods"]=periods
    ps=run["periods"]
    if not ps or len(set(ps))!=len(ps) or not set(ps)<=cfg["datasets"].keys():
        raise ValueError("Missing or duplicate selected period")
    if run["charge"] not in ("matter","antimatter","both"): raise ValueError("Invalid charge")
    cfg['grid']=expand_grid(cfg['grid'],path.parent,run['charge'])
    if not cfg["grid"]: raise ValueError("No cells for this charge: supply a charge-matched grid")
    seen=[]
    for g in cfg["grid"]:
        r=edges(g["radius"]); p=edges(g["pt_bins"])
        if len(r)!=2 or len(g["ct_bins_by_pt"])!=len(p)-1: raise ValueError("Invalid grid")
        for ct in g["ct_bins_by_pt"]: edges(ct)
    for cell in planned_cells(cfg):
        a,b,r,s,c,d=(cell[k] for k in ('pt_lo','pt_hi','radius_lo','radius_hi','ct_lo','ct_hi'))
        for pl,ph,rl,rh,cl,ch in seen:
            if max(a,pl)<min(b,ph) and ((a,b)!=(pl,ph) or
                (max(r,rl)<min(s,rh) and max(c,cl)<min(d,ch))):
                raise ValueError("Overlapping cells or inconsistent pT normalization groups")
        seen.append((a,b,r,s,c,d))
    return cfg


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
