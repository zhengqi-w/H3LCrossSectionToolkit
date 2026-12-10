"""Export the exact charge-resolved adaptive grid of a previous joint study."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import yaml


def convert(archive, template, output):
    with np.load(archive,allow_pickle=False) as src:
        meta=json.loads(str(src['metadata']))
        cells=src['cells']
    rad,pt,cts=(meta[k] for k in ('rad_cm','pt_GeV','ct_by_pt_cm'))
    output.mkdir(parents=True,exist_ok=True)
    with (output/'grid.csv').open('x') as f:
        tab=csv.writer(f,lineterminator='\n')
        tab.writerow(['cell','charge','pt_lo','pt_hi','radius_lo','radius_hi','ct_lo','ct_hi'])
        for i,(q,p,r0,r1,t0,t1) in enumerate(cells):
            tab.writerow([i,('matter','antimatter')[q],pt[p],pt[p+1],rad[r0],rad[r1],cts[p][t0],cts[p][t1]])
    for q,charge in enumerate(('matter','antimatter')):
        bands={}
        for _,p,r0,r1,t0,t1 in cells[cells[:,0]==q]:
            bands.setdefault((p,r0,r1),[]).append((cts[p][t0],cts[p][t1]))
        grid=[]
        for (p,r0,r1),ranges in sorted(bands.items()):
            ranges.sort()
            if any(a[1]!=b[0] for a,b in zip(ranges,ranges[1:])):
                raise ValueError('Noncontiguous input ct bins')
            grid.append(dict(radius=[rad[r0],rad[r1]],pt_bins=pt[p:p+2],
                ct_bins_by_pt=[[a[0] for a in ranges]+[ranges[-1][1]]]))
        from CodeSpace.CrossSection.pipeline import read_yaml
        cfg=read_yaml(template)
        cfg['grid']=grid
        cfg['run'].update(charge=charge,periods=list(reversed(list(cfg['datasets']))))
        with (output/f'{charge}.yaml').open('x') as f: yaml.safe_dump(cfg,f,sort_keys=False)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('archive','template','output'): ap.add_argument(name,type=Path)
    args=ap.parse_args()
    convert(**vars(args))
