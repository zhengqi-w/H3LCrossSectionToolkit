import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd

from CodeSpace.CrossSection import direct_scan as ds, direct_templates as dt
from CodeSpace.CrossSection.direct_axes import COARSE, MATERIAL
from CodeSpace.CrossSection.grid3d.layout import Layout
from CodeSpace.CrossSection.material_compare import assess, compare
from CodeSpace.CrossSection import material_audit as qa
from CodeSpace.CrossSection.material_pool import pool_map
from CodeSpace.tests.test_direct_multiplier import fixture


class DirectMaterial(unittest.TestCase):
    def test_geometry_and_pooling(self):
        r = MATERIAL.radius
        self.assertEqual(len(r)-1,16)
        self.assertEqual(list(r[:3]),[0,1.5,2.1])
        a = np.full((32,2,MATERIAL.size),100.)
        a[0,:,3] = 15  # at one multiplier the second half lacks support
        a[:,:,30:32] = 5  # outermost radius: merge with its neighbor, full ct
        mapping = pool_map(a)
        self.assertEqual(mapping[2],mapping[3])
        self.assertNotEqual(mapping[1],mapping[2])
        self.assertEqual(len(set(mapping[28:32])),1)
        self.assertNotEqual(mapping[31],mapping[32])  # never crosses q,p
        a[:,:,0:2] = 0
        self.assertNotEqual(pool_map(a)[1],pool_map(a)[2])  # never borrow material across 1.5 cm
        b = dt.truth_bin(np.zeros(3,int),np.full(3,3.),np.array([1.499,1.5,1.501]),np.ones(3),MATERIAL)
        self.assertNotEqual(b[0]//2,b[1]//2)
        self.assertEqual(b[1]//2,b[2]//2)

    def test_two_archives_same_roots_and_pinned_scan(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            root = Path(tmp)
            fixture(root,copies=12)
            lay = Layout(root/"accepted")
            lay.work.mkdir(parents=True)
            lay.pre.mkdir()
            (lay.pre/"run.json").write_text("{}")
            df = pd.DataFrame(dict(cell_id=[1,2,3],Nraw=[98.,100.,95.],Nraw_stat=6.,group=0,pre_mc=100,wp_eff=.8,
                                   pt_lo=2.,pt_hi=3.,radius_lo=[.8,3,3],radius_hi=[1.1,4,4],
                                   ct_lo=[1,2,4],ct_hi=[2,4,8],status="accepted"))
            df.to_csv(lay.work/"grid_status.csv",index=False)
            cfg = {"scan":{"lifetime_ps":[220.,300.,10.],"reference_tau_ps":263.2}}
            def replay(l,cfg,cell,g):
                q,r = [(0,1.),(0,3.1),(1,3.1)][cell["cell_id"]-1]
                ct = np.full(100,r*dt.M/2.5)
                return dt.truth_bin(np.full(100,q),np.full(100,2.5),np.full(100,r),ct,g),ct
            def run_scan(src,out,pin):
                with patch.object(ds,"frozen_grid",return_value=(lay,cfg,df,df)), patch.object(ds,"replay",replay):
                    ds.scan(src,lay.base,out,"log-slope",inner_zero=pin)
            for g in (COARSE,MATERIAL):
                src = root/(g.name+".npz")
                dt.build(root,src,g.name)
                run_scan(src,root/g.name,False)
            cache = root/"material.npz"
            with patch.object(qa,"frozen_grid",return_value=(lay,cfg,df,df)), patch.object(qa,"replay",replay):
                receipt = qa.audit(cache,lay.base,root/"audit",cache)
                self.assertEqual(receipt["reco_rows"],300)
                self.assertEqual(receipt["total_entries"],32*32*4*12)
                self.assertTrue(all(receipt["reference_checks"].values()))
                self.assertEqual(pd.read_csv(root/"audit/reco_support.csv").shape[0],3*32)
                compared = qa.audit(cache,lay.base,root/"other_audit",reference_audit=root/"audit")
                self.assertTrue(all(compared["reference_calibration_checks"].values()))
            with np.load(cache) as z:
                archive = dict(z)
                np.testing.assert_array_equal(z["absorption_audit"][:,1],0)
                self.assertTrue(np.all(z["absorption_audit"][:,2]==1.85))
                np.testing.assert_array_equal(z["endpoint_entries"].sum(axis=(1,2)),32*12*3)
            run_scan(cache,root/"pinned",True)
            h = pd.read_csv(root/"pinned/material_H.csv")
            measured = h.H.notna() & (h.group_r_hi<=1.5)
            self.assertTrue(measured.any())
            np.testing.assert_array_equal(h.H[measured],0.)
            self.assertFalse(h.inner_constraint_applied[~measured].any())
            self.assertTrue(h.H.isna().any())
            result = compare(root/"coarse",root/"coarse.npz",root/"material",root/"compare.json")
            self.assertEqual(result["status"],"inconclusive_missing_support_or_ties")
            self.assertEqual(result["comparison"],"grid_only")
            # One violating factor vetoes the pin; a hole must not become H=0.
            archive["absorption_audit"][7,1:] = [1,1.5]
            invalid = root/"inner_abs.npz"
            np.savez(invalid,**archive)
            with self.assertRaisesRegex(ValueError,"--inner-zero"):
                run_scan(invalid,root/"veto",True)
            self.assertFalse((root/"veto").exists())
            archive["atom_group"][0] += 1
            np.savez(invalid,**archive)
            self.assertFalse(qa.compare_tables(invalid,cache)["atom_group"])
            with self.assertRaisesRegex(ValueError,"pool map"):
                ds.read_templates(invalid)

    def test_pin_only_supported_training_inner_not_holdout(self):
        from CodeSpace.tests.test_direct_multiplier import hists, toy_rows
        p,e = hists()
        e[ds.ONE,:,1,:,2] *= .94
        e[5,:,:,:,2] = 0.
        tau = np.array([220.,263.2,300.])
        resp = ds.Response(toy_rows(),tau,263.2)
        args = (p,e,resp,tau,263.2,np.full(4,100.),np.full(4,6.),np.zeros(4,int),"log-slope")
        _,a = ds.evaluate(*args)
        _,b = ds.evaluate(*args,zero_mask=np.arange(dt.NBIN)==2)
        self.assertNotEqual(a["log_slope"][2],0.)
        self.assertEqual(b["log_slope"][2],0.)
        self.assertTrue(np.isnan(b["ratio_train"][5,2]))
        np.testing.assert_array_equal(a["ratio_injection"],b["ratio_injection"])
        np.testing.assert_array_equal(a["ratio_train"][:,0],b["ratio_train"][:,0])

    def test_comparison_records_no_improvement_and_uses_common_injections(self):
        tau = np.array([230.,263.2,300.])
        f = dt.FACTORS
        def model(slope):
            mu = 100*np.exp((f[None,:,None]-1)*np.array([0.,0.,slope,slope]) +
                            (tau[:,None,None]-263.2)*np.array([0.,.006,.006,0.]))
            a = dict(factors=f,tau_ps=tau,tau_ref_ps=263.2,mu=mu,var=mu,
                     asimov_1x=mu[1,ds.ONE],fit_yield_stat=np.full(4,4.),cell_id=np.arange(4),
                     group=np.zeros(4,int),injected_y=mu[1],expected_profile_minus_1x_jk=np.zeros((8,32)))
            return dict(a,**{k:np.ones(4) for k in ("pt_lo","pt_hi","radius_lo","radius_hi","ct_lo","ct_hi")})
        a,b = model(-.2),model(-.1)
        self.assertEqual(assess(a,a)["status"],"unchanged")
        both = assess(a,b)
        self.assertEqual(both["status"],"no_consistent_improvement")
        self.assertEqual(both["shared_holdout_by_grid"]["coarse"]["injections"]["1.5"]["material"]["best_f"],2.)
        b["injected_y"] = a["injected_y"]
        self.assertEqual(assess(a,b)["status"],"worse_both")


if __name__ == "__main__":
    unittest.main()
