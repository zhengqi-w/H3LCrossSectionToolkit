"""Display the complete discrete scan and test the value of relative radial yields."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from .likelihood import profile
from .grid3d.layout import save


def expected_test(mu, var, expected, errors, pt, radius):
    """Nested shape fits to the *same* noiseless nominal data, profiling lifetime in both."""
    profiles=[]
    for labels in (pt,np.column_stack([pt,radius])):
        groups=np.unique(labels,axis=0,return_inverse=True)[1].ravel()
        z,_=profile(mu,var,expected,errors,groups)
        profiles.append(z.min(axis=0)-z.min())
    if np.any(profiles[1]>profiles[0]+1e-6):
        raise ValueError("Extra radial normalizations worsened a nested Asimov fit")
    return profiles


def render(scan,name):
    with np.load(scan/"folded.npz") as a: data=dict(a)
    with np.load(scan/"scan.npz") as a: fit=dict(a)
    f,tau,z,ze=(fit[k] for k in ("factors","tau_ps","chi2","expected_chi2"))
    meta=json.loads((scan/"summary.json").read_text())
    if not np.all(data["supported"]) or not np.isfinite(z).all() or not np.isfinite(fit["injection_chi2"]).all():
        raise ValueError("Cannot display a fitted contour for an unsupported production")
    f0=int(np.flatnonzero(f==1)[0]);t0=float(data["tau_ref_ps"]);k0=int(np.flatnonzero(tau==t0)[0])
    d=z-z.min();ie,je=np.unravel_index(np.argmin(d),d.shape)
    green="#007b66";blue="#46699b";ochre="#bc6822"
    profiles=expected_test(data["mu"],data["var"],data["asimov_1x"],data["fit_yield_stat"],data["group"],data["radius_lo"])
    if not np.allclose(profiles[0],ze.min(axis=0)-ze.min(),atol=1e-6):
        raise ValueError("Nominal normalization test does not reproduce the saved expected profile")
    rows=data["mu"][k0]
    groups=data["group"]
    low=data["radius_lo"];high=data["radius_hi"]
    out=scan/"joint_radius_pt_ct.pdf"
    with PdfPages(out) as pdf:
        fig,ax=plt.subplots(1,2,figsize=(12.4,5),layout="constrained")
        ax[0].plot(f,d.min(axis=0),"o-",ms=3,color=green,label="Data, lifetime profiled")
        ax[0].plot(f,profiles[0],"s--",ms=2.5,color=blue,label="1x Asimov, data precision")
        ax[0].axhline(1,color=".6",lw=.8);ax[0].axvline(1,color=".6",ls=":",lw=.8)
        ax[0].set(xlabel="Absorption multiplier",ylabel=r"Profile $\Delta\chi^2$",xlim=(f[0],f[-1]),ylim=(0,None))
        ax[0].legend(frameon=False)
        m=ax[1].pcolormesh(f,tau,d,shading="nearest",vmin=0,vmax=12,cmap="viridis",rasterized=True)
        levels=[v for v in (1.,2.30,6.18) if v<d.max()]
        if levels:
            lines=ax[1].contour(f,tau,d,levels=levels,colors="white",linewidths=.75)
            ax[1].clabel(lines,fontsize=8,fmt="%g")
        ax[1].plot(f[je],tau[ie],"*",ms=13,color="orange",mec="black",clip_on=False)
        ax[1].axvline(1,color="white",ls=":",lw=.8)
        k=tau[d.min(axis=1)<=12]
        ax[1].set(xlabel="Absorption multiplier",ylabel="Lifetime (ps)",xlim=(f[0],f[-1]),
                  ylim=(max(tau[0],min(k[0],t0)-4),min(tau[-1],max(k[-1],t0)+4)))
        fig.colorbar(m,ax=ax[1],label=r"$\Delta\chi^2$ (color capped at 12)")
        flag="; grid edge" if meta["data"]["best_on_axis_edge"] else ""
        fig.suptitle(f"LHC25 Pb-Pb | both | {name} | grid minimum {f[je]:g}x, {tau[ie]:g} ps{flag}")
        pdf.savefig(fig);plt.close(fig)
        fig,ax=plt.subplots(1,2,figsize=(12.4,4.8),layout="constrained")
        for i,level in enumerate(fit["injection_f"]):
            zz=fit["injection_chi2"][i];p=zz.min(axis=0)-zz.min()
            ax[0].plot(f,p,".-",ms=3,label=f"{level:g}x injected, {f[p.argmin()]:g}x fitted")
        ax[0].set(xlabel="Absorption multiplier",ylabel=r"Profile $\Delta\chi^2$",ylim=(0,5),
                  title="Independent HyperDir chunks; fixed G4list response")
        ax[0].axhline(1,color=".6",lw=.8);ax[0].legend(frameon=False,fontsize=8)
        kp=f<=2
        r=ze.min(axis=0)-ze[:,f0].min()
        se=np.array([meta["expected_1x"]["profile_minus_1x_transport_jk_se"][f"{x:g}"] for x in f])
        ax[1].errorbar(f[kp],r[kp],yerr=se[kp],fmt="o",ms=4,color=blue,capsize=3,
                       label="1x Asimov; error = transport jackknife SE")
        ax[1].axhline(1,color=".6",lw=.8);ax[1].axhline(0,color=".6",lw=.6)
        ax[1].set(xlabel="Absorption multiplier",ylabel=r"$\chi^2_{prof}(f)-\chi^2_{prof}(1)$",title="Expected local resolving power")
        ax[1].legend(frameon=False,fontsize=8)
        fig.suptitle(f"Transport validation | {name}");pdf.savefig(fig);plt.close(fig)
        fig,ax=plt.subplots(1,2,figsize=(12.4,4.8),layout="constrained")
        for p,style,label in zip(profiles,["o-","s--"],["One norm per reco pT: radial yields kept","One norm per reco (pT,R): radial yields removed"]):
            ax[0].plot(f,p,style,ms=3,label=label)
        ax[0].set(xlabel="Absorption multiplier",ylabel=r"1x Asimov profile $\Delta\chi^2$",ylim=(0,None))
        ax[0].axhline(1,color=".6",lw=.8);ax[0].legend(frameon=False,fontsize=8)
        i15=int(np.flatnonzero(f==1.5)[0])
        for g in np.unique(groups):
            ix=groups==g
            pairs=np.unique(np.c_[low[ix],high[ix]],axis=0);vs=[]
            for lo,hi in pairs:
                j=ix&(low==lo)&(high==hi);vs.append(rows[i15,j].sum()/rows[f0,j].sum())
            ax[1].plot(pairs.mean(axis=1),vs,"o-",ms=3,label=f"{data['pt_lo'][ix][0]:g}-{data['pt_hi'][ix][0]:g}")
        ax[1].axhline(1,color=".5",lw=.8)
        ax[1].set(xlabel="Reco decay radius (cm)",ylabel="Folded yield (1.5x / 1x)",title=f"Before floating pT norms; lifetime {t0:g} ps")
        ax[1].legend(title="Reco pT (GeV/c)",frameon=False,fontsize=8)
        fig.suptitle(f"Information carried by relative radial yields | {name}");pdf.savefig(fig);plt.close(fig)
        # Evaluate exactly the two profiled Data points; signed contributions can cancel.
        j1=int(np.argmin(z[:,f0]))
        def pulls(k,j):
            m,v=data["mu"][k,j],data["var"][k,j]
            zz,pred=profile(m[None,:],v[None,:],data["fit_yield"],data["fit_yield_stat"],groups)
            scale=pred[0]/m
            pull=(data["fit_yield"]-pred[0])/np.sqrt(data["fit_yield_stat"]**2+scale**2*v)
            np.testing.assert_allclose(pull@pull,z[k,j],rtol=1e-8,atol=1e-8)
            return pull
        p1,pbest=pulls(j1,f0),pulls(ie,je)
        rr,ri=np.unique(np.c_[low,high],axis=0,return_inverse=True);ri=ri.ravel()
        signed=np.bincount(ri,weights=p1*p1-pbest*pbest,minlength=len(rr))
        np.testing.assert_allclose(signed.sum(),z[j1,f0]-z[ie,je],rtol=1e-8,atol=1e-8)
        fig,ax=plt.subplots(1,2,figsize=(12.4,5),layout="constrained")
        labels=[f"{l:g}-{h:g}" for l,h in rr]
        ax[0].bar(np.arange(len(rr)),signed,color=np.where(signed>=0,green,ochre))
        ax[0].axhline(0,color=".3",lw=.7);ax[0].set_xticks(np.arange(len(rr)),labels,rotation=65)
        ax[0].set(xlabel="Reco radius interval (cm)",ylabel=r"$\chi^2_R(1)-\chi^2_R(\hat f)$",
                  title=f"Signed contributions; sum = {signed.sum():.2f}")
        idx=np.lexsort((data["ct_lo"],data["pt_lo"],low))
        ax[1].plot(np.arange(len(idx)),p1[idx],".",ms=4,color=blue,label=f"1x; {tau[j1]:g} ps")
        ax[1].plot(np.arange(len(idx)),pbest[idx],"o",ms=3,mfc="none",mec=ochre,label=f"Best {f[je]:g}x; {tau[ie]:g} ps")
        for v in (0,-2,2): ax[1].axhline(v,color=".7",lw=.65,ls="-" if v==0 else ":")
        ax[1].set(xlabel="Accepted cells ordered by radius, pT, ct",ylabel="Signed residual / total stat. error",
                  title="Lifetime and pT normalizations profiled at each point")
        ax[1].legend(frameon=False,fontsize=8)
        fig.suptitle(f"What drives the observed profile? | {name}")
        pdf.savefig(fig);plt.close(fig)
    save(scan/"radial_yield_information.json",dict(factors=f.tolist(),pt_norm=profiles[0].tolist(),
         pt_radius_norm=profiles[1].tolist(),inclusion="same accepted QA cells, same 1x Asimov and WP-corrected mass-fit errors, tau profiled",
         data_radius_intervals=rr.tolist(),data_chi2_1x_minus_best_by_radius=signed.tolist(),
         data_tau_at_1x_ps=float(tau[j1]),data_chi2_1x_minus_best=float(signed.sum()),
         interpretation="Conditional on fixed transport templates; per-R normalization removes radial yield differences."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scan",type=Path,required=True);p.add_argument("--name",required=True)
    a=p.parse_args();render(a.scan,a.name)
