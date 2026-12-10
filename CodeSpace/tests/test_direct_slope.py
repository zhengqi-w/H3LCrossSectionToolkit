"""Predeclared method checks: shared anchor, support, noise, curvature and lifetime."""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd

from CodeSpace.CrossSection import direct_scan as ds
from CodeSpace.CrossSection import direct_templates as dt
from CodeSpace.CrossSection.direct_slope import fit_log_slope
from CodeSpace.CrossSection.grid3d.layout import Layout
from CodeSpace.tests.test_direct_multiplier import hists, toy_rows


class DirectSlope(unittest.TestCase):
    def test_dense_gls_signs_anchor_and_support(self):
        rng = np.random.default_rng(431)
        x = (dt.FACTORS-1)[:, None]
        n = rng.uniform(50, 400, (len(x), 5))
        truth = np.array([.1, -.1, .05, -.02, -.01])
        raw = np.exp(x*truth + rng.normal(0,.015,n.shape))
        raw[ds.ONE] = 1.
        raw[6,0] = np.nan
        raw[:ds.ONE,2] = np.nan  # no evidence below nominal
        raw[ds.ONE,3] = np.nan
        support = np.isfinite(raw)
        moments = np.stack((n,n),axis=1)
        w,beta = fit_log_slope(raw,moments,support)
        for b in (0,1,4):
            k = (x[:,0] != 0) & support[:,b]
            covariance = np.diag(1/n[k,b]) + 1/n[ds.ONE,b]
            inv_x = np.linalg.solve(covariance,x[k,0])
            expected = (inv_x @ np.log(raw[k,b])) / (inv_x @ x[k,0])
            self.assertAlmostEqual(beta[b],expected,places=12)
        self.assertGreater(beta[0],0.)  # even in the innermost band
        self.assertLess(beta[1],0.)
        self.assertTrue(np.isnan(w[6,0]))
        self.assertTrue(np.isnan(w[x[:,0]!=0,2]).all())
        self.assertTrue(np.isnan(w[:,3]).all())
        self.assertEqual(w[ds.ONE,2],1.)
        np.testing.assert_array_equal(w[ds.ONE,[0,1,4]],1.)
        deleted = raw.copy()
        deleted[5,1] = np.nan
        _, b2 = fit_log_slope(deleted,moments,support)
        self.assertTrue(np.isnan(b2[1]))  # deletion cannot silently change fitted factor set

    def test_seeded_weak_count_fluctuations_at_null(self):
        counts = np.random.default_rng(419).poisson(600,(32,1000)).astype(float)
        r = counts/counts[ds.ONE]
        w,b = fit_log_slope(r,np.stack((counts,counts),axis=1),np.isfinite(r))
        j = list(dt.FACTORS).index(.75)
        self.assertLess(w[j].std(),.15*r[j].std())
        self.assertLess(abs(w[j].mean()-1),.002)
        self.assertTrue((b>0).any() and (b<0).any())

    def test_curvature_failure_and_lifetime_attribution(self):
        p,e = hists()
        x = dt.FACTORS-1
        e[...,2] = (120*np.exp(-.015*x-.09*x*np.exp(-(x/.75)**2)))[:,None,None,None]
        tau = np.array([220.,240.,263.2,284.,300.])
        r = ds.Response(toy_rows(),tau,263.2)
        inputs = (r,tau,263.2,np.full(4,90.),np.full(4,6.),np.zeros(4,int))
        d,da = ds.evaluate(p,e,*inputs)
        s,sa = ds.evaluate(p,e,*inputs,estimator="log-slope")
        for k in ("expected","injected_y","ratio_injection","ratio_injection_jk_se","injection_missing_rows"):
            np.testing.assert_array_equal(da[k],sa[k])
        c = s["method_comparison"]
        np.testing.assert_allclose(c["expected_profile_minus_1x"]["direct"],
                                   ds.contrast(da["expected_chi2"]))
        h = c["heldout"]["0.75"]
        self.assertEqual(h["direct"]["best_f"],.75)
        self.assertEqual(h["log-slope"]["best_f"],.25)
        self.assertLess(c["log-slope_shape"]["rms_model"][2],c["direct_shape"]["rms_model"][2])
        self.assertLess(h["log-slope"]["distance_reduction_toward_1x"],0.)
        for case in c["lifetime_only"].values():
            for rec in case.values():
                self.assertEqual(rec["f_error"],0.)
                self.assertEqual(rec["tau_error_ps"],0.)
        # Give the independent injection at true 1x an endpoint-shape impurity.
        # A nonnominal inferred f is then false attribution by construction.
        e[ds.ONE,:,1,:,2] *= .94
        shifted,a = ds.evaluate(p,e,*inputs,estimator="log-slope")
        np.testing.assert_array_equal(a["ratio_train"],sa["ratio_train"])
        for case in shifted["method_comparison"]["lifetime_only"].values():
            self.assertNotEqual(case["log-slope"]["best_f"],1.)

    def test_paired_jackknife_refits_slope_and_preserves_holes(self):
        p,e = hists()
        e[:, :, 0, 0, 1] *= np.exp(.015*(dt.FACTORS[:,None]-1))
        e[6,:,:, :,2] = 0
        tau = np.array([220.,263.2,290.])
        r = ds.Response(toy_rows(),tau,263.2)
        z,a = ds.evaluate(p,e,r,tau,263.2,np.full(4,110.),np.full(4,6.),np.zeros(4,int),"log-slope")
        self.assertGreater(a["log_slope_jk_se"][1],0)
        self.assertTrue(np.isnan(a["ratio_train"][6,2]))
        self.assertTrue(np.isnan(a["expected_chi2"][:,6]).all())
        self.assertIsNone(z["method_comparison"]["expected_profile_minus_1x"]["log-slope"][6])
        self.assertEqual(z["method_comparison"]["heldout"]["0.75"]["log-slope"]["status"],"incomplete")
        self.assertTrue(np.all(np.array(a["profile_minus_1x_jk"])[:,ds.ONE]==0))

    def test_independent_archives_without_data_model_selection(self):
        p,e = hists()
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            lay = Layout(root/"accepted")
            lay.work.mkdir(parents=True)
            lay.pre.mkdir()
            (lay.pre/"run.json").write_text("{}")
            g = pd.DataFrame(dict(cell_id=[10,12,14,16],status="accepted",Nraw=90.,Nraw_stat=6.,
                                  pt_lo=2.,pt_hi=3.,ct_lo=[1.,4.,4.,1.],ct_hi=[4.,10.,10.,4.],
                                  radius_lo=[1.,1.,5.,5.],radius_hi=[2.,2.,8.,8.],pre_mc=100,wp_eff=.8))
            g.to_csv(lay.work/"grid_status.csv",index=False)
            src = root/"templates.npz"
            np.savez(src,pt=dt.PT,radius=dt.R,ct_split=dt.CT_SPLIT,schema=dt.SCHEMA,
                     factors=dt.FACTORS,production=p,surviving=e)
            for name in ds.ESTIMATORS:
                cfg = {"scan":{"lifetime_ps":[200.,320.,20.],"reference_tau_ps":263.2}}
                with patch.object(ds,"frozen_grid",return_value=(lay,cfg,g,g)), \
                     patch.object(ds,"replay",side_effect=toy_rows()):
                    ds.scan(src,lay.base,root/name,name)
            with np.load(root/"direct/folded.npz") as d, np.load(root/"log-slope/folded.npz") as s:
                self.assertEqual(str(s["estimator"]),"log-slope")
                self.assertEqual(s.files,d.files)
                np.testing.assert_array_equal(d["asimov_1x"],s["asimov_1x"])
            c = json.loads((root/"log-slope/method_comparison.json").read_text())
            self.assertNotIn("data",c)
            self.assertIn("paired_difference_jk_se",c["expected_profile_minus_1x"])


if __name__ == "__main__":
    unittest.main()
