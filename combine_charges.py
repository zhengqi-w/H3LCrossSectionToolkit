"""Common f,tau fit to disjoint matter/antimatter samples (independent pT norms)."""
import argparse
import json
from pathlib import Path

from CodeSpace.CrossSection.convention import CONVENTION

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def combine(work,output):
    charges,stats,scans=[],[],[]
    for base in work:
        conf=json.loads((base/'preparation/run.json').read_text())['config']
        scan_dir=base/'work/Scan'
        meta=json.loads((scan_dir/'summary.json').read_text())
        if meta.get("convention") != CONVENTION:
            raise ValueError("Both charge scans must use reco-only MC and WP-corrected Data")
        charges.append(meta['charge'])
        stats.append((conf['scan'],conf['datasets'],meta['periods'],meta['events'],meta['generated']))
        with np.load(scan_dir/'scan.npz') as a:
            if str(a.get("convention")) != CONVENTION:
                raise ValueError("Charge scan archive convention disagrees with summary")
            scans.append({k:a[k] for k in ('tau_ps','fraction','chi2','asimov')})
    if sorted(charges)!=['antimatter','matter'] or stats[0]!=stats[1]: raise ValueError('Expected matched periods, input calibration and disjoint charge runs')
    a,b=scans
    f,t=a['fraction'],a['tau_ps']
    if not np.array_equal(f,b['fraction']) or not np.array_equal(t,b['tau_ps']): raise ValueError('Incompatible parameter grids')
    z=a['chi2']+b['chi2']; ideal=a['asimov']+b['asimov']
    output.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(output/'joint_charges.npz',fraction=f,tau_ps=t,chi2=z,asimov=ideal,convention=CONVENTION)
    i,j=np.unravel_index(z.argmin(),z.shape)
    fig,ax=plt.subplots(1,2,figsize=(10,4.4),layout='constrained')
    for name,s in zip(charges+[ 'Joint'],[a['chi2'],b['chi2'],z]):
        ax[0].plot(f,s.min(0)-s.min(),label=name)
    ax[0].legend(frameon=False);ax[0].set(xlabel='Absorption multiplier',ylabel=r'Profile $\Delta\chi^2$')
    im=ax[1].pcolormesh(f,t,z-z.min(),shading='nearest',rasterized=True)
    ax[1].plot(f[j],t[i],'*',color='orange',ms=12)
    ax[1].set(xlabel='Common multiplier',ylabel='Common lifetime (ps)')
    fig.colorbar(im,ax=ax[1],label=r'$\Delta\chi^2$');fig.savefig(output/'joint_charges.pdf');plt.close(fig)
    print(f'Grid minimum: {f[j]:g}x, {t[i]:g} ps; chi2={z[i,j]:g}')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('work',nargs=2,type=Path);ap.add_argument('--output',required=True,type=Path)
    combine(**vars(ap.parse_args()))
