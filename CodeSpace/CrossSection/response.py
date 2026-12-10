"""Fold per-candidate truth variations through the exact reconstructed selection."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import uproot

from .pipeline import FLAGS, sha

from .likelihood import C, M, axis, exposure, fold, mix_weights, profile, write_scan


def wp_table(path):
    rows = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip()[0] not in '-.0123456789': continue
        cols = [float(x) for x in line.split()]
        if len(cols)==9 and cols[:2]==[-1,-1]: cols=cols[2:]
        if len(cols)!=7 or tuple(cols[:4]) in rows: raise ValueError(f"Ambiguous WP: {line}")
        rows[tuple(cols[:4])] = cols[4:6]
    return rows


def only(paths, what):
    paths = list(paths)
    if len(paths)!=1: raise ValueError(f"Expected one {what}, found {paths}")
    return paths[0]


def load_rows(cfg,base,maps,mix,out):
    from hipe4ml.model_handler import ModelHandler
    import ROOT
    ROOT.gROOT.SetBatch(True)
    meta, rows = [], []
    charge = cfg['run']['charge']
    groups=sorted({(lo,hi) for g in cfg['grid'] for lo,hi in zip(g['pt_bins'],g['pt_bins'][1:])})
    suffix = '' if charge=='both' else '_'+charge
    for ir,g in enumerate(cfg['grid']):
        shard = base/f'radius_{ir:02d}'
        prod = shard/'production'
        state = json.loads((prod/'manifest.json').read_text())
        if state.get('dry_run') is not False or state.get('exit_code')!=0 or [x['stage'] for x in state['stages']]!=['train','wp','analysis'] or any(x['exit_code']!=0 for x in state['stages']):
            raise ValueError(f"Incomplete native production: {prod}")
        native = json.loads((prod/'resolved_config.json').read_text())
        profile_cfg = native['analysis']['mode_profiles']['pt_ct']
        if any([native['analysis']['selection'].get('additional_data_selection_general'),profile_cfg.get('additional_data_selection'),profile_cfg.get('centrality_selection')]):
            raise ValueError("Additional analysis selection needs explicit MC replay")
        paths = native['common']['path']
        mass = native['common']['parameters']
        fits = only(Path(paths['output_dir']).rglob('corrections_all.csv'),'mass yield table')
        fitted = pd.read_csv(fits).set_index('label',verify_integrity=True)
        rootpath = fits.with_name('spectrum.root')
        with uproot.open(rootpath) as rootfile:
            canvases = {key.split('/')[-1]:key for key,cl in rootfile.classnames(recursive=True,cycle=False).items() if cl=='TCanvas'}
        rootfile = ROOT.TFile.Open(str(rootpath))
        table = wp_table(only(Path(paths['wp_dir']).glob('WorkingPoint*'+suffix+'.txt'),'native WP table'))
        expected = sum(len(c)-1 for c in g['ct_bins_by_pt'])
        if len(table)!=expected or len(fitted)!=expected: raise ValueError(f"Incomplete WP or mass grid {shard}")
        for ip,(pl,ph) in enumerate(zip(g['pt_bins'],g['pt_bins'][1:])):
            ct_edges = g['ct_bins_by_pt'][ip]
            for cl,ch in zip(ct_edges,ct_edges[1:]):
                label = f'pt_{pl:g}_{ph:g}_ct_{cl:g}_{ch:g}'
                fit = fitted.loc[label]
                cut,eff = table[pl,ph,cl,ch]
                if not (np.isfinite([fit.raw,fit.raw_err,fit.chi2_ndf,cut,eff]).all() and fit.raw>0 and fit.raw_err>0 and fit.chi2_ndf>=0 and 0<eff<=1 and np.isclose(fit.bdt_efficiency,eff)):
                    raise ValueError(f"Invalid native fit or WP: {ir} {label}: {fit.to_dict()}")
                artifact=label+suffix
                model = Path(paths['model_dir'])/f'Model_BDT_{artifact}.pkl'
                handler = ModelHandler()
                handler.load_model_handler(str(model))
                snap = Path(paths['snapshot_dir'])
                with uproot.open(snap/f'data_{artifact}.root') as src:
                    tree=src['O2hypcands']
                    d = pd.DataFrame(dict(tree.arrays(handler.get_training_columns()+['model_output'],library='np',entry_stop=300)))
                    selected_data=sideband_count=0
                    sl,sh=native['preprocess']['bdt']['side_band_edges']
                    for batch in tree.iterate(['model_output','fMassH3L'],step_size='32 MB',library='np'):
                        sideband_count+=np.count_nonzero((batch['fMassH3L']<sl)|(batch['fMassH3L']>sh))
                        selected_data+=np.count_nonzero((batch['model_output']>cut)&(batch['fMassH3L']>=mass['mass_min'])&(batch['fMassH3L']<=mass['mass_max']))
                if d.empty or not np.allclose(handler.predict(d,output_margin=True),d.model_output,atol=1e-5):
                    raise ValueError(f"Model does not replay saved native data scores: {model}")
                with uproot.open(snap/f'mc_{artifact}.root') as src:
                    m = pd.DataFrame(dict(src['O2mchypcands'].arrays(library='np')))
                signal_count=int(((m.fMassH3L>sl)&(m.fMassH3L<sh)).sum())
                rl,rh = g['radius']
                if not ((m.fDecRad>rl)&(m.fDecRad<rh)&(m.fPt>pl)&(m.fPt<ph)&(m.fCt>cl)&(m.fCt<ch)).all():
                    raise ValueError(f"Native snapshot escaped 3D cell: {label}")
                if charge!='both' and not (m.fIsMatter.astype(bool)==(charge=='matter')).all(): raise ValueError("Charge mismatch")
                prep=native['preprocess']['bdt']
                if not prep.get('use_calibrated_tpc_nsigma',False) and 'fNSigmaHe' in handler.get_training_columns():
                    sl,sh=prep.get('side_band_edges',[2.95,3.02])
                    shift=m.loc[(m.fMassH3L>sl)&(m.fMassH3L<sh),'fNSigmaHe'].mean()
                    if not np.isfinite(shift): raise ValueError("Undefined native MC PID mean shift")
                    m['fNSigmaHe']-=shift
                selected = m[FLAGS].astype(bool).all(axis=1) & m.fMassH3L.between(mass['mass_min'],mass['mass_max'])
                pre = int(selected.sum())
                m = m.loc[selected].copy()
                m = m.loc[handler.predict(m,output_margin=True)>cut]
                if m.empty: raise ValueError(f"Zero post-WP MC: {ir} {label}")
                period = m.fPeriodIndex.to_numpy(int) if 'fPeriodIndex' in m else np.zeros(len(m),dtype=int)
                if ('fPeriodIndex' not in m and len(mix)>1) or not np.all((period>=0)&(period<len(mix))): raise ValueError("Missing/invalid MC period labels")
                pt,eta,r,ct = [m[x].to_numpy(float) for x in ('fAbsGenPt','fGenEta','fGenDecRad','fGenCt')]
                if not np.all(np.isfinite(ct)&(ct>=0)&(abs(np.arcsinh(pt*np.sinh(eta)/np.hypot(pt,M)))<cfg['scan']['gen_abs_y_max'])): raise ValueError("Outside truth rapidity or ct support")
                q = (m.fGenPt.to_numpy()<0).astype(int)
                if not np.all((q==0)==m.fIsMatter.astype(bool)): raise ValueError("Truth/reco charge mismatch")
                rows.append((ct,exposure(maps,q,pt,eta,r),mix[period]))
                canvas_path=canvases['canvas_frame_data_'+label]
                canvas=rootfile.Get(canvas_path)
                frame=rootfile.Get(canvas_path.replace('/fit_canvases/canvas_frame_', '/fit_frames/frame_'))
                diag=frame.findObject('h3l_mass_fit_diagnostics') if frame else None
                fitdiag=json.loads(diag.GetTitle()) if diag else {}
                pdf=out/'mass_fits'/f'R_{rl:g}_{rh:g}_{artifact}.pdf'
                canvas.SaveAs(str(pdf))
                if not pdf.is_file() or pdf.stat().st_size<1000: raise ValueError(f"Missing fit PDF {pdf}")
                meta.append(dict(shard=shard.name,label=label,radius_lo=rl,radius_hi=rh,pt_lo=pl,pt_hi=ph,ct_lo=cl,ct_hi=ch,group=groups.index((pl,ph)),
                    raw=fit.raw,raw_err=fit.raw_err,chi2_ndf=fit.chi2_ndf,significance=fit.significance,
                    score=cut,wp_eff=eff,post_data=selected_data,sideband_replayed=int(sideband_count),signal_window_replayed=signal_count,pre_mc=pre,post_mc=len(m),replay_eff=len(m)/pre,model_sha256=sha(model),
                    data_fit_reliable=fitdiag.get('data',{}).get('reliable'),mc_fit_reliable=fitdiag.get('mc',{}).get('reliable'),
                    post_mc_by_period=json.dumps(np.bincount(period,minlength=len(mix)).tolist())))
        rootfile.Close()
    return pd.DataFrame(meta),rows


def run_scan(cfg,base):
    out=base/'joint_scan'
    (out/'mass_fits').mkdir(parents=True,exist_ok=True)
    s=cfg['scan']
    mix,info=mix_weights(cfg)
    with np.load(s['hazard']) as maps: cells,rows=load_rows(cfg,base,maps,mix,out)
    cells.to_csv(out/'cells.csv',index=False)
    write_scan(cfg,out,cells,rows,mix,info)
