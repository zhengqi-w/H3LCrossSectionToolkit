"""Collect all native signal extractions, including the status of missing fits."""
import csv
import json
import math
from pathlib import Path

from .pipeline import planned_cells, sha


def extract(cfg,base):
    from .response import wp_table
    results=[]
    cache={}
    suffix='' if cfg['run']['charge']=='both' else '_'+cfg['run']['charge']
    for c in planned_cells(cfg):
        shard=base/c['shard']; label=c['label']; rec=dict(c)
        try:
            if shard not in cache:
                prod=shard/'production'
                state=json.loads((prod/'manifest.json').read_text())
                if state.get('dry_run') is not False or state.get('exit_code')!=0:
                    raise ValueError('native production not complete')
                paths=json.loads((prod/'resolved_config.json').read_text())['common']['path']
                tables=list(Path(paths['output_dir']).rglob('corrections_all.csv'))
                wps=list(Path(paths['wp_dir']).glob('WorkingPoint*'+suffix+'.txt'))
                if len(tables)!=1 or len(wps)!=1: raise ValueError('missing or ambiguous native yields/WP')
                with tables[0].open() as stream:
                    rows=list(csv.DictReader(stream))
                fits={r['label']:r for r in rows}
                if len(fits)!=len(rows): raise ValueError('duplicate mass-fit rows')
                cache[shard]=fits,wp_table(wps[0]),Path(paths['model_dir'])
            fits,wp,models=cache[shard]
            row=fits[label]
            model=models/f'Model_BDT_{label}{suffix}.pkl'
            score,eff=wp[c['pt_lo'],c['pt_hi'],c['ct_lo'],c['ct_hi']]
            raw,err=(float(row[k]) for k in ['raw','raw_err'])
            if not all(map(math.isfinite,[raw,err,score,eff])) or err<=0 or not 0<eff<=1:
                raise ValueError('invalid fit or WP')
            rec.update(status='fitted',Nraw=raw,Nraw_stat=err,wp_score=score,wp_eff=eff,
                       chi2_ndf=row['chi2_ndf'],significance=row['significance'],model_sha256=sha(model))
        except (OSError,KeyError,ValueError) as exc:
            rec.update(status='incomplete',reason=str(exc))
        results.append(rec)
    target=base/'grid_yields.csv'
    with target.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0].keys())[:8]+['status','Nraw','Nraw_stat','wp_score','wp_eff','chi2_ndf','significance','model_sha256','reason'])
        w.writeheader();w.writerows(results)
    missing=sum(r['status']!='fitted' for r in results)
    print(f'{target}: {len(results)-missing}/{len(results)} fitted cells',flush=True)
    if missing: raise ValueError(f'{missing} cells incomplete; see status/reason in {target}')

