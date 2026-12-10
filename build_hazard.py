"""Construct radial absorption hazards from existing HyperDir endpoint records."""

import json
from pathlib import Path

import numpy as np
import uproot

TRAIN=(.5,1.,2.,4.,5.)
INJECT=(.25,1.,1.25,2.,5.,8.)
PT=np.arange(1.,10.001,.5)
ETA=np.array([0.,.35,.7,1.05,1.55,2.2])
R=np.arange(1201)*.1
SHAPE=(2,2,len(PT)-1,len(ETA)-1,len(R))  # HyperDir chunk fold, charge, pt, eta, radius cell
M=2.99131
C=.0299792458


def read_fac(fac, trees):
    p=trees/f"absorption_tree_hypertriton_x{fac:g}.root"
    fields=("pt","eta","pdg","startX","startY","endX","endY","endReason","event")
    h,piece,d=(np.zeros(SHAPE) for _ in range(3))
    counters=np.zeros((2,2),int)
    first=np.inf
    with uproot.open(p) as f:
        t=f["hypertritoncandidates"]
        meta=json.loads(str(f["production_chunk_index_json"]))
        assert meta["factor"]==fac and t.num_entries==meta["entries"]
        offs=[c["event_offset"] for c in meta["chunks"]]
        for a in t.iterate(fields,step_size=300_000,library="np"):
            pt=a["pt"].astype(float)
            eta=a["eta"].astype(float)
            y=np.arcsinh(pt*np.sinh(eta)/np.hypot(pt,M))
            keep=(pt>=PT[0])&(pt<PT[-1])&(abs(y)<1)
            p0,eta=pt[keep],abs(eta[keep])
            a={k:v[keep] for k,v in a.items()}
            assert not np.any((a["startX"]!=0)|(a["startY"]!=0))
            r=np.hypot(a["endX"].astype(float),a["endY"].astype(float))
            absb=a["endReason"]==2
            q=a["pdg"]<0
            fld=(np.searchsorted(offs,a["event"],side="right")-1)%2
            bins=[np.searchsorted(z,x,side="right")-1 for x,z in ((p0,PT),(eta,ETA),(r,R))]
            bins[-1]=np.minimum(bins[-1],SHAPE[-1]-1)
            idx=np.ravel_multi_index((fld,q,*bins),SHAPE)
            for target,sel,w in ((h,idx,None),(piece,idx,r-R[bins[-1]]),(d,idx[absb],None)):
                target += np.bincount(sel,weights=w,minlength=h.size).reshape(SHAPE)
            if absb.any():
                first=min(first,r[absb].min())
            counters+=np.bincount(2*fld[absb]+q[absb],minlength=4).reshape(2,2)
    exposure=.1*np.cumsum(h[...,:0:-1],axis=-1)[...,::-1] + piece[...,:-1]
    assert first>1.5 and (exposure[d[...,:-1]>0]>0).all()
    audit={"path":str(p),"bytes":p.stat().st_size,"mt_ns":p.stat().st_mtime_ns,
           "mc_rows":meta["entries"],"first_absorption_R":float(first),"absorption_counts":counters.tolist()}
    print(f"x{fac:g}: absorption starts at {first:.5f} cm",flush=True)
    return exposure,d[...,:-1].copy(),audit


def main(trees, output):
    output.mkdir(parents=True, exist_ok=True)
    data={fac:read_fac(fac, trees) for fac in sorted(set(TRAIN)|set(INJECT))}
    den=sum(data[f][0][0]*f for f in TRAIN)
    num=sum(data[f][1][0] for f in TRAIN)
    def integr(d,n):
        rate=np.divide(n,d,out=np.zeros_like(n),where=d>0)
        return np.pad(np.cumsum(.1*rate,axis=-1),((0,0),(0,0),(0,0),(1,0)))
    train=integr(den,num)
    others={f"holdout_x{f:g}":integr(data[f][0][1],data[f][1][1]) for f in INJECT}
    assert np.all(train[...,R<=1.5]==0)
    path=output/"radial_hazard.npz"
    temp=path.with_suffix(".tmp.npz")
    np.savez_compressed(temp,pt=PT,eta=ETA,r=R,train=train,train_exposed=den>0,**others)
    temp.replace(path)
    (output/"radial_hazard_provenance.json").write_text(json.dumps({
        "method":"absorption counts divided by exposure in radial shells, depth accumulated by radius",
        "train":TRAIN,"injections":INJECT,"train_fold":0,"injection_fold":1,
        "inputs":{str(f):row[2] for f,row in data.items()},
    },indent=2)+"\n")


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trees", type=Path)
    parser.add_argument("output", type=Path)
    main(**vars(parser.parse_args()))
