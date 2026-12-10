"""Count native training signal and sideband background before attempting sparse grids."""
from array import array
import csv
import json
import os
import sys

import yaml

from .pipeline import make_native, planned_cells


def plot_occupancy(base):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    data=pd.read_csv(base/'training_occupancy.csv')
    groups=list(data.groupby(['pt_lo','pt_hi']))
    fig,axs=plt.subplots(2,len(groups),figsize=(3*len(groups)+1,6),squeeze=False,layout='constrained')
    for row,(key,title) in enumerate([('signal_window_mc','Reco MC signal window'),('sideband_data','Data sidebands')]):
        vmax=max(2,data[key].max())
        for col,((p0,p1),d) in enumerate(groups):
            a=axs[row,col];cm=plt.get_cmap('viridis')
            from matplotlib.collections import PatchCollection
            from matplotlib.patches import Rectangle
            boxes=[Rectangle((x.ct_lo,x.radius_lo),x.ct_hi-x.ct_lo,x.radius_hi-x.radius_lo) for x in d.itertuples()]
            colors=PatchCollection(boxes,cmap=cm,norm=LogNorm(vmin=1,vmax=vmax),edgecolor='0.8',linewidth=.4)
            colors.set_array(np.ma.masked_equal(d[key].to_numpy(),0));a.add_collection(colors);a.autoscale()
            if row==0:a.set_title(f'{p0:g} < pT < {p1:g} GeV/c')
            if col==0:a.set_ylabel('Reco radius (cm)')
            if row==1:a.set_xlabel('Reco ct (cm)')
        fig.colorbar(colors,ax=list(axs[row]),label=title+' candidates')
    fig.suptitle('Training support before BDT selection | white cells have zero candidates')
    fig.savefig(base/'training_occupancy.pdf');plt.close(fig)


def audit(cfg,base,root):
    os.environ.update(H3L_TOOLKIT_ROOT=str(root),H3L_WORK_ROOT=str(base/'occupancy'))
    sys.path.insert(0,str(root/'src/python'))
    import ROOT
    from h3l_toolkit.config import resolve_config
    from h3l_toolkit.training.config import resolve_bdt_config
    from h3l_toolkit.training.orchestration import BDTPreProcess
    ROOT.gROOT.SetBatch(True)
    # Use the identical native calibrated frames; remove only the per-shard R
    # restriction so the entire grid can be counted in a single pass per tree.
    native=make_native(cfg,cfg['grid'][0],root)
    del native['selection']['radius']
    path=base/'occupancy.yaml';path.write_text(yaml.safe_dump(native))
    options=resolve_bdt_config(resolve_config(path,root=root).data)
    task=BDTPreProcess(options)
    periods=task.period_rdfs or [dict(data_rdf=task.data_rdf,mc_rdf=task.mc_rdf)]
    cells=list(planned_cells(cfg))
    ptgroups=sorted(set((c['pt_lo'],c['pt_hi']) for c in cells))
    totals=[[0,0] for _ in cells]
    for entry in periods:
        for k,rdf in enumerate([entry['data_rdf'],entry['mc_rdf']]):
            lo,hi=options.get('side_band_edges',[2.95,3.02])
            rdf=rdf.Filter(f'fMassH3L<{lo} || fMassH3L>{hi}' if k==0 else f'fIsReco && fMassH3L>{lo} && fMassH3L<{hi}')
            charge=cfg['run']['charge']
            if charge!='both': rdf=rdf.Filter('fIsMatter' if charge=='matter' else '!fIsMatter')
            jobs=[]
            for ip,(pl,ph) in enumerate(ptgroups):
                ids=[i for i,c in enumerate(cells) if (c['pt_lo'],c['pt_hi'])==(pl,ph)]
                rr=sorted({cells[i][key] for i in ids for key in ('radius_lo','radius_hi')})
                cc=sorted({cells[i][key] for i in ids for key in ('ct_lo','ct_hi')})
                # A dedicated strict-edge counter deals with values exactly on
                # internal boundaries of adjacent (or wider) requested cells.
                def book(node,name):
                    return node.Histo2D((name,'',len(rr)-1,array('d',rr),len(cc)-1,array('d',cc)),'fDecRad','fCt')
                node=rdf.Filter(f'fPt>{pl} && fPt<{ph}')
                aligned=all(rr.index(cells[i]['radius_hi'])-rr.index(cells[i]['radius_lo'])==1 and
                            cc.index(cells[i]['ct_hi'])-cc.index(cells[i]['ct_lo'])==1 for i in ids)
                if aligned:
                    node=node.Filter(' && '.join([f'fDecRad!={x}' for x in rr]+[f'fCt!={x}' for x in cc]))
                h=book(node,'occupancy_'+str(ip))
                correction=[]
                for i in ids:
                    if aligned:
                        correction.append(None)
                        continue
                    c=cells[i];rl,rh,cl,ch=[c[x] for x in ('radius_lo','radius_hi','ct_lo','ct_hi')]
                    # ROOT histogram intervals are [lo,hi); remove the lower edges only.
                    edge=node.Filter(f'(fDecRad=={rl} && fCt>={cl} && fCt<{ch}) || (fCt=={cl} && fDecRad>{rl} && fDecRad<{rh})').Count()
                    correction.append(edge)
                jobs.append((h,rr,cc,ids,correction))
            for h,rr,cc,ids,correction in jobs:
                values=h.GetValue()
                for i,edge in zip(ids,correction):
                    c=cells[i]
                    n=int(values.Integral(rr.index(c['radius_lo'])+1,rr.index(c['radius_hi']),
                          cc.index(c['ct_lo'])+1,cc.index(c['ct_hi'])))
                    totals[i][k]+=n-(int(edge.GetValue()) if edge is not None else 0)
    rows=[dict(**c,sideband_data=b,signal_window_mc=s,has_both_classes=bool(b and s)) for c,(b,s) in zip(cells,totals)]
    with (base/'training_occupancy.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary=dict(cells=len(rows),empty_signal=sum(s==0 for b,s in totals),empty_background=sum(b==0 for b,s in totals),
                 missing_class=sum(not(b and s) for b,s in totals))
    (base/'training_occupancy.json').write_text(json.dumps(summary,indent=2))
    plot_occupancy(base)
    print(json.dumps(summary),flush=True)
    return summary
