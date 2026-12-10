"""Fold per-candidate truth variations through the exact reconstructed selection."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import uproot

from .pipeline import FLAGS, sha

C = .0299792458  # cm/ps
M = 2.99131


def axis(spec, anchor):
    lo, hi, step = spec
    if not 0 < lo <= anchor <= hi or step <= 0 or hi <= lo:
        raise ValueError(f"Invalid scan range {spec} with reference {anchor}")
    return np.unique(np.r_[np.arange(lo, hi, step), hi, anchor])


def exposure(maps, q, pt, eta, radius):
    idx = []
    for values, key in [(pt, 'pt'), (abs(eta), 'eta'), (radius, 'r')]:
        j = np.searchsorted(maps[key], values, side='right') - 1
        if not np.all((j >= 0) & (j < len(maps[key])-1)):
            raise ValueError(f"Truth outside HyperDir {key} support; no extrapolation")
        idx.append(j)
    p, e, r = idx
    if not maps['train_exposed'][q, p, e, r].all():
        raise ValueError("Unsupported charge/pt/eta/r transport cell")
    a = maps['train'][q, p, e, r]
    b = maps['train'][q, p, e, r+1]
    h = a+(b-a)*(radius-maps['r'][r])/np.diff(maps['r'])[r]
    if not np.all(np.isfinite(h) & (h >= 0)) or np.any(h[radius < 1.5] != 0):
        raise ValueError("Invalid HyperDir optical depth")
    return h


def mix_weights(cfg):
    s = cfg['scan']
    events, den = [], []
    for name in cfg['run']['periods']:
        ds = cfg['datasets'][name]
        with uproot.open(ds['analysisresults_path']) as ar:
            h, ed = ar[s['event_hist']].to_numpy()
            lo, hi = s['centrality']
            if not (lo in ed and hi in ed):
                raise ValueError("Centrality interval splits event histogram bins")
            events.append(float(h[(ed[:-1] >= lo) & (ed[1:] <= hi)].sum()))
        n = 0
        with uproot.open(ds['mc_path']) as mc:
            trees = [k for k in mc.keys(recursive=True,cycle=False) if k.split('/')[-1]=='O2mchypcands']
            if not trees: raise ValueError(f"No MC trees in {ds['mc_path']}")
            for key in trees:
                for a in mc[key].iterate(['fGenPt','fGenEta','fIsTwoBodyDecay'],library='np',step_size='32 MB'):
                    pt = abs(a['fGenPt'])
                    y = np.arcsinh(pt*np.sinh(a['fGenEta'])/np.hypot(pt,M))
                    lo, hi = s['gen_pt']
                    n += np.count_nonzero(a['fIsTwoBodyDecay'].astype(bool) & (pt >= lo) & (pt < hi) & (abs(y)<s['gen_abs_y_max']))
        den.append(int(n))
    if min(events)<=0 or min(den)<=0: raise ValueError("Empty event or generator normalization")
    return np.array(events)/sum(events)/den, dict(events=events, generated=den, periods=cfg['run']['periods'])


def profile(mu, var, raw, err, groups):
    # Profile independent Gaussian MC template nuisances and one amplitude per group.
    chi = np.zeros(mu.shape[:-1])
    pred = np.empty_like(mu)
    for group in np.unique(groups):
        k = groups==group
        m,v = mu[...,k], var[...,k]
        y,e = raw[k], err[k]**2
        a = y.sum()/m.sum(axis=-1)
        for _ in range(100):
            scale = a[...,None]
            d = y-scale*m
            vv = e+scale**2*v
            step = (m*d/vv + scale*v*(d/vv)**2).sum(axis=-1)/(m*m/vv).sum(axis=-1)
            a = a+step
            if not np.all(np.isfinite(a) & (a>0)): raise ValueError("Unphysical group normalization")
            if np.max(abs(step/a)) < 1e-10: break
        else: raise ValueError("Unconverged normalization")
        scale = a[...,None]
        pred[...,k] = scale*m
        chi += ((y-scale*m)**2/(e+scale**2*v)).sum(axis=-1)
    return chi, pred


def fold(rows, f, tau, t0):
    # Each entry belongs to one reconstructed cell. This evaluates the exact
    # two-dimensional grid without discretizing truth decay length.
    mu = np.zeros((len(tau),len(f),len(rows)))
    var = np.zeros_like(mu)
    for i,(ct,h,w) in enumerate(rows):
        for start in range(0,len(ct),8192):
            sel = slice(start,start+8192)
            a = np.exp(-np.outer((1/tau-1/t0)/C, ct[sel]))
            b = np.exp(-np.outer(h[sel], f-1))*w[sel,None]
            mu[:,:,i] += a@b
            var[:,:,i] += (a*a)@(b*b)
    if not np.all(np.isfinite(mu)&(mu>0)&np.isfinite(var)&(var>0)):
        raise ValueError("Empty or invalid folded template")
    return mu, var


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
                if not (fit.raw>0 and fit.raw_err>0 and np.isfinite(fit.chi2_ndf) and fit.chi2_ndf>=0 and 0<eff<=1 and np.isclose(fit.bdt_efficiency,eff)):
                    raise ValueError(f"Invalid native fit or WP: {ir} {label}: {fit.to_dict()}")
                artifact=label+suffix
                model = Path(paths['model_dir'])/f'Model_BDT_{artifact}.pkl'
                handler = ModelHandler()
                handler.load_model_handler(str(model))
                snap = Path(paths['snapshot_dir'])
                with uproot.open(snap/f'data_{artifact}.root') as src:
                    tree=src['O2hypcands']
                    d = pd.DataFrame(dict(tree.arrays(handler.get_training_columns()+['model_output'],library='np',entry_stop=300)))
                    selected_data=0
                    for batch in tree.iterate(['model_output','fMassH3L'],step_size='32 MB',library='np'):
                        selected_data+=np.count_nonzero((batch['model_output']>cut)&(batch['fMassH3L']>=mass['mass_min'])&(batch['fMassH3L']<=mass['mass_max']))
                if d.empty or not np.allclose(handler.predict(d,output_margin=True),d.model_output,atol=1e-5):
                    raise ValueError(f"Model does not replay saved native data scores: {model}")
                with uproot.open(snap/f'mc_{artifact}.root') as src:
                    m = pd.DataFrame(dict(src['O2mchypcands'].arrays(library='np')))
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
                    score=cut,wp_eff=eff,post_data=selected_data,pre_mc=pre,post_mc=len(m),replay_eff=len(m)/pre,model_sha256=sha(model),
                    data_fit_reliable=fitdiag.get('data',{}).get('reliable'),mc_fit_reliable=fitdiag.get('mc',{}).get('reliable'),
                    post_mc_by_period=json.dumps(np.bincount(period,minlength=len(mix)).tolist())))
        rootfile.Close()
    return pd.DataFrame(meta),rows


def run_scan(cfg,base):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out=base/'joint_scan'
    (out/'mass_fits').mkdir(parents=True,exist_ok=True)
    s=cfg['scan']; t0=s['reference_tau_ps']
    f,tau=axis(s['fraction'],1),axis(s['lifetime_ps'],t0)
    mix,info=mix_weights(cfg)
    with np.load(s['hazard']) as maps: cells,rows=load_rows(cfg,base,maps,mix,out)
    cells.to_csv(out/'cells.csv',index=False)
    mu,var=fold(rows,f,tau,t0)
    y,e,gr=(cells[k].to_numpy() for k in ('raw','raw_err','group'))
    z,p=profile(mu,var,y,e,gr)
    ref=(np.flatnonzero(tau==t0)[0],np.flatnonzero(f==1)[0])
    asimov,_=profile(mu,var,p[ref],e,gr)
    if asimov[ref]>1e-8 or asimov[ref]-asimov.min()>1e-8: raise ValueError("Reference Asimov failed")
    i,j=np.unravel_index(z.argmin(),z.shape)
    delta=z-z.min()
    np.savez_compressed(out/'scan.npz',tau_ps=tau,fraction=f,chi2=z,asimov=asimov,expectation=p[i,j],raw=y,raw_err=e)
    fig,ax=plt.subplots(1,3,figsize=(13,4.4),layout='constrained')
    im=ax[0].pcolormesh(f,tau,delta,shading='nearest',cmap='viridis',rasterized=True)
    levels=[v for v in [2.30,6.18] if delta.max()>v]
    if levels: ax[0].contour(f,tau,delta,levels=levels,colors='white',linewidths=.9)
    ax[0].plot(f[j],tau[i],'*',color='orange',ms=12)
    ax[0].set(xlabel='Absorption multiplier',ylabel='Lifetime (ps)')
    fig.colorbar(im,ax=ax[0],label=r'$\Delta\chi^2$')
    for a,x,k,label in [(ax[1],f,0,'Absorption multiplier'),(ax[2],tau,1,'Lifetime (ps)')]:
        a.plot(x,delta.min(k),label='Data');a.plot(x,(asimov-asimov.min()).min(k),'--',label='1x Asimov')
        a.axhline(1,color='gray',lw=.8);a.set(xlabel=label,ylabel=r'Profile $\Delta\chi^2$',ylim=(0,None));a.legend(frameon=False)
    fig.suptitle('Reconstructed radius, pT and ct | '+', '.join(info['periods'])+' | '+cfg['run']['charge'])
    fig.savefig(out/'lifetime_absorption_profile.pdf');plt.close(fig)
    fig,ax=plt.subplots(2,1,figsize=(8,6),layout='constrained',sharex=True)
    x=np.arange(len(y))
    ax[0].errorbar(x,y,yerr=e,fmt='o',label='DSCB mass-fit signal');ax[0].plot(x,p[i,j],'s',mfc='none',label='Folded prediction')
    ax[0].set_ylabel('Raw signal');ax[1].plot(x,cells.wp_eff,'o',label='Native WP efficiency')
    ax[1].plot(x,cells.replay_eff,'s',mfc='none',label='Replay on all selected MC')
    for a in ax:a.legend(frameon=False)
    ax[1].set(xlabel='Reconstructed grid cell (cells.csv order)',ylabel='BDT efficiency',ylim=(0,1.05))
    fig.savefig(out/'cell_response_qa.pdf');plt.close(fig)
    info.update(cells=len(cells),raw_signal_sum=float(y.sum()),tau_ps=float(tau[i]),fraction=float(f[j]),chi2_min=float(z.min()),
                ndf=len(y)-len(np.unique(gr))-2,minimum_on_edge=bool(i in (0,len(tau)-1) or j in (0,len(f)-1)),
                period_mc_row_weights=mix.tolist(),charge=cfg['run']['charge'],hazard_sha256=sha(s['hazard']),
                normalization='per reconstructed pt within this charge mode',asimov_chi2_at_reference=float(asimov[ref]))
    (out/'summary.json').write_text(json.dumps(info,indent=2,allow_nan=False))
    print(json.dumps(info,indent=2),flush=True)
