"""Standalone direct multiplier contracts; no production run or Farm paths needed."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
import uproot

from CodeSpace.CrossSection import direct_scan as ds, direct_templates as dt
from CodeSpace.CrossSection.grid3d.layout import Layout


def arrays():
    # An absorbed primary has NO weak endpoint coordinates. The three surviving
    # rows populate two R bins and two charges, with deliberately unequal weights.
    a = dict(event=np.zeros(4, int), track=np.arange(4), pt=np.full(4, 2.5),
             pdg=np.array([1,1,1,-1])*1010010030, eta=np.zeros(4), ptWeight=np.array([2.,3.,5.,7.]),
             isDecay=np.array([1,0,1,1]), isTwoBody=np.array([1,0,1,1]),
             isAbsorbed=np.array([0,1,0,0]), endReason=np.array([1,2,1,1]))
    a.update({k: np.zeros(4) for k in ("startX","startY","startZ","endY","endZ")})
    a["endX"] = np.array([1.,np.nan,3.1,3.1])
    return a


def fixture(folder, copies=1):
    manifest = dict(schema="hypertriton_absorption_pt_reweighted_v1", weight_branch="ptWeight",
                    spectrum={"name":"fixture"}, factors={})
    a = arrays()
    a["absoX"] = np.where(a["isAbsorbed"]!=0,1.85,np.nan)
    a["absoY"] = np.where(a["isAbsorbed"]!=0,0.,np.nan)
    a = {k:np.tile(v,copies) for k,v in a.items()}
    size = len(a["pt"])
    n = 4*dt.BLOCKS
    rows = [dict(first_entry=size*i, stop_entry=size*(i+1), event_offset=i, events=1,
                 generation_seed=i+1, transport_seed=i+101) for i in range(n)]
    for f in dt.FACTORS:
        key = f"{f:g}"
        dest = folder / f"absorption_tree_hypertriton_x{key}.root"
        ev = {k:np.tile(v,n) for k,v in a.items()}
        ev["event"] = np.repeat(np.arange(n),size)
        meta = dict(entries=size*n, factor=f, signature="sig", chunks=[dict(c) for c in rows])
        if f == 7.5:
            meta["chunks"][1]["transport_seed"] += 500
        item = dict(factor=f, source_sha256="src", index_signature="sig", entries=size*n)
        with uproot.recreate(dest) as root:
            root["production_chunk_index_json"] = json.dumps(meta)
            root["pt_weight_provenance_json"] = json.dumps(dict(item, spectrum=manifest["spectrum"],
                                                                weight_branch="ptWeight"))
            root["truth_schema_json"] = json.dumps({"schema":"hypertriton_transport_truth_v1"})
            root.mktree("hypertritoncandidates", {k:v.dtype for k,v in ev.items()}).extend(ev)
        manifest["factors"][key] = dict(item,weighted_sha256=dt.sha(dest))
    (folder/"pt_weight_manifest.json").write_text(json.dumps(manifest))


def hists():
    shape = (len(dt.FACTORS), 2, 3, dt.BLOCKS)
    p = np.full((*shape,dt.NQP), 1000.)
    e = np.zeros((*shape,dt.NBIN))
    for k, f in enumerate(dt.FACTORS):
        e[k, :, :, :, :3] = np.array([125.,100.,120./(1.+0.24*(f-1))])
    return p, e


def toy_rows():
    return [(np.full(100,b),np.full(100,ct)) for b,ct in ((0,2.),(1,9.),(2,9.),(2,4.))]


class DirectMultiplier(unittest.TestCase):
    def test_actual_schema_weighted_primary_and_decay_only(self):
        a = arrays()
        p, e = (np.zeros((2,3*dt.BLOCKS,n)) for n in (dt.NQP,dt.NBIN))
        report = dt.accumulate(a,0,np.array([[0,4,0,1,1,2]]),p,e)
        self.assertEqual(report,[4,4,3,0])
        np.testing.assert_array_equal(p.sum(axis=(1,2)),[17,87])
        np.testing.assert_array_equal(e.sum(axis=(1,2)),[14,78])
        b = dt.truth_bin(np.array([0,0,1]),np.full(3,2.5),np.array([1.,3.1,3.1]),
                         dt.M*np.array([1.,3.1,3.1])/2.5)
        np.testing.assert_array_equal(e[0,0,b],[2,5,7])
        a["event"][1] = 1
        with self.assertRaisesRegex(ValueError,"chunk event"):
            dt.accumulate(a,0,np.array([[0,4,0,1,1,2]]),p,e)

    def test_real_root_round_trip_all_factors(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            fixture(path)
            out = path/"templates.npz"
            dt.build(path,out)
            p,e = ds.read_templates(out)
            with np.load(out) as z:
                self.assertEqual(z["chunks"].shape,(32,32,6))
                np.testing.assert_array_equal(z["counts"][:,2],96)
            np.testing.assert_array_equal(p[0,0].sum(axis=(1,2)),17*np.array([16,8,8]))
            np.testing.assert_array_equal(e[0,0].sum(axis=(1,2)),14*np.array([16,8,8]))
            with self.assertRaises(FileExistsError):
                dt.build(path,out)
            (path/"absorption_tree_hypertriton_x0.25.root").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError,"SHA256"):
                dt.build(path,path/"other.npz")

    def test_production_normalization_and_independent_reference(self):
        p,e = hists()
        j = list(dt.FACTORS).index(1.5)
        p[j] *= 2
        w = ds.ratio(p,e)
        self.assertEqual(w[j,0],.5)
        self.assertAlmostEqual(w[j,2],.5/1.12)
        np.testing.assert_array_equal(w[ds.ONE,:3],1.)
        e[ds.ONE,:,1,:,0] *= .8
        self.assertAlmostEqual(ds.ratio(p,e,1,2)[ds.ONE,0],.8)
        self.assertEqual(ds.ratio(p,e)[ds.ONE,0],1.)

    def test_fold_profile_and_missing(self):
        p,e = hists()
        tau = np.array([200.,240.,263.2,300.])
        resp = ds.Response(toy_rows(),tau,263.2)
        m,v,_ = resp.fold(ds.ratio(p,e))
        j = list(dt.FACTORS).index(1.5)
        np.testing.assert_allclose(m[2,j],[100,100,100/1.12,100/1.12])
        np.testing.assert_allclose(v[2,j],[100,100,100/1.12**2,100/1.12**2])
        y = .9*m[1,j]
        # Multiple free reco-pT normalizations must not absorb the R shape.
        z,_ = ds.surface(np.concatenate([m,m],axis=2),np.concatenate([v,v],axis=2),
                         np.r_[y,2*y],np.full(8,3.),np.repeat([0,1],4))
        self.assertEqual(np.unravel_index(z.argmin(),z.shape),(1,j))
        results,a = ds.evaluate(p,e,resp,tau,263.2,y,np.full(4,3.),np.zeros(4,int))
        self.assertEqual(results["heldout_injections"]["1.5"]["best_f"],1.5)
        self.assertGreater(results["expected_1x"]["profile_minus_1x"]["1.25"],0.)
        self.assertEqual(results["expected_1x"]["profile_minus_1x"]["1"],0.)
        np.testing.assert_allclose(a["ratio_train_jk_se"][:,:3],0,atol=1e-14)
        e[j,:,:, :,2] = 0
        m,v,missing = resp.fold(ds.ratio(p,e))
        np.testing.assert_array_equal(missing[j],[0,0,100,100])
        self.assertTrue(np.isnan(m[:,j,2:]).all())
        s = ds.summary(ds.surface(m,v,y,np.ones(4),np.zeros(4,int))[0],tau)
        self.assertIsNone(s["profile"][j])
        self.assertEqual(s["status"],"incomplete_grid")
        outside = ds.Response([(np.array([0,-1]),np.array([1.,2.]))],tau,263.2)
        self.assertTrue(np.all(outside.fold(ds.ratio(p,e))[2] == 1))

    def test_scan_delivers_same_asimov_with_declared_axes(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            layout = Layout(root/"old")
            layout.work.mkdir(parents=True)
            layout.pre.mkdir()
            (layout.pre/"run.json").write_text("{}")
            rows = toy_rows()
            grid = pd.DataFrame(dict(cell_id=[0,2,3,4],pt_lo=2.,pt_hi=3.,radius_lo=[1,1,5,5],
                                     radius_hi=[2,2,8,8],ct_lo=[1,4,4,1],ct_hi=[4,10,10,4],
                                     pre_mc=100,wp_eff=.8,status="accepted",Nraw=[90.,98.,85.,92.],Nraw_stat=6.))
            grid.to_csv(layout.work/"grid_status.csv",index=False)
            cfg = {"scan":{"lifetime_ps":[220.,280.,10.],"reference_tau_ps":263.2}}
            archive = root/"toy.npz"
            p,e = hists()
            np.savez(archive,schema=dt.SCHEMA,factors=dt.FACTORS,pt=dt.PT,radius=dt.R,
                     ct_split=dt.CT_SPLIT,production=p,surviving=e)
            out = root/"scan"
            with patch.object(ds,"frozen_grid",return_value=(layout,cfg,grid,grid)), \
                 patch.object(ds,"replay",side_effect=rows):
                ds.scan(archive,layout.base,out)
            with np.load(out/"folded.npz") as z, np.load(out/"scan.npz") as ref:
                self.assertEqual(json.loads(str(z["axes_json"]))["mu"],["tau","f","cell"])
                np.testing.assert_array_equal(z["cell_id"],grid.cell_id)
                np.testing.assert_allclose(z["asimov_1x"],ref["expected"])
                np.testing.assert_allclose(z["raw"],grid.Nraw)
                np.testing.assert_allclose(z["fit_yield"],grid.Nraw/grid.wp_eff)
                np.testing.assert_allclose(z["fit_yield_stat"],grid.Nraw_stat/grid.wp_eff)
                surface = ds.surface(z["mu"],z["var"],z["asimov_1x"],z["fit_yield_stat"],z["group"])[0]
                np.testing.assert_allclose(surface,ref["expected_chi2"])


if __name__ == "__main__":
    unittest.main()
