import os
import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import yaml

from CodeSpace.CrossSection.pipeline import expand_grid, load_config, make_native, planned_cells
from CodeSpace.CrossSection.response import axis, exposure, fold, profile, wp_table
from CodeSpace.CrossSection.yields import extract
from CodeSpace.CrossSection.grid3d.layout import Layout,cells,settings
from CodeSpace.CrossSection.grid3d.prepare import count


class WorkflowTest(unittest.TestCase):
    def test_reco_response_is_independent_of_classifier(self):
        from unittest.mock import patch
        import pandas as pd
        from CodeSpace.CrossSection.grid3d.extraction import reco_mc
        from CodeSpace.CrossSection.geometry import FLAGS
        flags = {k:[True]*5 for k in FLAGS}
        flags["fIsReco"][-1] = False
        data = pd.DataFrame(dict(flags, fMassH3L=[2.96, 3.0, 3.04, 3.1, 3.0],
                                 model_output=[-100., 0., 100., 100., 100.]))
        c = dict(key="test")
        cfg = {"mass":{"mass_min":2.96,"mass_max":3.04}}
        with patch("CodeSpace.CrossSection.grid3d.extraction.frame",return_value=data):
            selected = reco_mc(Layout("/unused"), c, cfg)
        self.assertEqual(selected.index.tolist(), [0,1,2])

    def test_fixed_wp_correction_in_each_cell(self):
        from CodeSpace.CrossSection.convention import fit_inputs
        y = np.array([8.,9.,5.]); e = np.array([2.,3.,1.]); eff = np.array([.5,.75,1.])
        m = np.array([[[14.,11.,4.]]]); v = m.copy(); group = np.zeros(3)
        obs, stat = fit_inputs(y,e,eff)
        np.testing.assert_allclose(obs,[16.,12.,5.])
        np.testing.assert_allclose(profile(m,v,obs,stat,group)[0], profile(m*eff,v*eff**2,y,e,group)[0])
        for invalid in (np.array([.8,0.,.6]), np.array([.8,np.nan,.6]), np.array([1.01,.8,.6])):
            with self.assertRaises(ValueError): fit_inputs(y,e,invalid)

    def test_3d_identity_and_charge(self):
        os.environ.setdefault('HYPER_INPUTS','/inputs')
        os.environ.setdefault('CROSS_SECTION_HAZARD','/calibration/hazard.npz')
        path=Path(__file__).parent/'configs/lhc25_fine.yaml'
        cfg=settings(path); planned=list(cells(cfg)); layout=Layout('/production')
        self.assertEqual(len({r['key'] for r in planned}),480)
        r=planned[74]
        self.assertEqual(layout.sample(r,'mc').parent,layout.pre/'SnapshotsData')
        self.assertIn('R_1.5_2.1_pt_4_5_ct_1_2.6',r['key'])
        self.assertNotEqual(r['key'],list(cells(settings(path,charge='antimatter')))[74]['key'])
        self.assertNotIn('shard',r)
        import uproot
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'isolate.root'
            with uproot.recreate(f) as tree:
                tree['O2hypcands']={k:np.array(v) for k,v in dict(fMassH3L=[2.90,2.99],
                    fDecRad=[1.8,1.7],fPt=[4.1,4.2],fCt=[1.5,1.8],fIsMatter=[True,False]).items()}
            self.assertEqual(count(f,'data',r,[2.95,3.02],'both'),1)
            with self.assertRaisesRegex(ValueError,'charge'): count(f,'data',r,[2.95,3.02],'matter')
            with self.assertRaisesRegex(ValueError,'fCt'): count(f,'data',dict(r,ct_lo=1.5),[2.95,3.02],'both')
    def test_routing(self):
        os.environ.setdefault('HYPER_INPUTS','/inputs')
        os.environ.setdefault('CROSS_SECTION_HAZARD','/calibration/hazard.npz')
        file=Path(__file__).parent/'configs/lhc25_smoke.yaml'
        cfg=load_config(file,'antimatter',['LHC23_PbPb_pass5','LHC25_PbPb_pass1'])
        g=cfg['grid']; self.assertEqual(sum(len(ct)-1 for v in g for ct in v['ct_bins_by_pt']),8)
        n=make_native(cfg,g[1],Path('/backend'))
        self.assertEqual(n['run']['matter'],'antimatter')
        self.assertEqual(n['selection']['radius'],{'min':5,'max':12.5})
        self.assertEqual(len(n['datasets']),2)
        self.assertEqual(n['training']['mc_pt_bin_var'],'fPt')
        with tempfile.TemporaryDirectory() as t:
            f=Path(t)/'cfg.yaml';cfg['grid'].append(g[0]);f.write_text(yaml.safe_dump(cfg))
            with self.assertRaises(ValueError): load_config(f)

    def test_table(self):
        with tempfile.TemporaryDirectory() as t:
            f=Path(t)/'wp'; f.write_text('# columns\n2 4 1 3.5 2.7 .76 8\n')
            self.assertEqual(wp_table(f)[2,4,1,3.5],[2.7,.76])

    def test_original_grid(self):
        os.environ.setdefault('HYPER_INPUTS','/inputs')
        os.environ.setdefault('CROSS_SECTION_HAZARD','/calibration/hazard.npz')
        folder=Path(__file__).parent/'configs'
        cfg=load_config(folder/'lhc25_fine.yaml')
        cells=list(planned_cells(cfg))
        self.assertEqual(len({(c['shard'],c['label']) for c in cells}),480)
        for q in ['matter','antimatter']:
            cfg['grid']=expand_grid({'cells_csv':'legacy174.csv'},folder,q)
            self.assertEqual(len(list(planned_cells(cfg))),87)

    def test_recovery(self):
        tau=axis([220,310,5],263.2); f=axis([.25,2,.25],1)
        rows=[(np.array([1.,2.])+2*i,np.array([.005,.008])+(.02 if i%2 else .0),
               np.array([8.,12.])) for i in range(8)]
        m,v=fold(rows,f,tau,263.2)
        i,j=np.flatnonzero(tau==245)[0],np.flatnonzero(f==1.5)[0]
        groups=np.arange(8)//4
        obs=m[i,j]*np.where(groups,.3,.7)
        z,_=profile(m,v,obs,np.sqrt(obs),groups)
        self.assertEqual(np.unravel_index(z.argmin(),z.shape),(i,j))
        self.assertLess(z[i,j],1e-18)
        self.assertTrue(np.allclose(m[tau==263.2,f==1],20))

    def test_no_extrapolation(self):
        h=np.zeros((2,1,1,3)); h[:,:,:,2]=.4
        maps=dict(pt=np.array([1,10]),eta=np.array([0,2]),r=np.array([0,1.5,3]),
                  train=h,train_exposed=np.ones((2,1,1,2),bool))
        args=[np.array([0,1]),np.array([2,3]),np.array([.4,.5])]
        np.testing.assert_allclose(exposure(maps,*args,np.array([1.,2.25])),[0,.2])
        with self.assertRaises(ValueError): exposure(maps,*args,np.array([1.,3.1]))

    def test_missing_fit_is_not_zero_signal(self):
        cfg=dict(run=dict(charge='both'),grid=[dict(radius=[2,4],pt_bins=[2,4],ct_bins_by_pt=[[1,2,3]])])
        with tempfile.TemporaryDirectory() as temp:
            base=Path(temp);sh=base/'radius_00'
            for sub in ['production','outputs','wp','models']: (sh/sub).mkdir(parents=True,exist_ok=True)
            (sh/'production/manifest.json').write_text(json.dumps(dict(exit_code=0,dry_run=False)))
            paths={key+'_dir':str(sh/sub) for key,sub in [('output','outputs'),('model','models'),('wp','wp')]}
            (sh/'production/resolved_config.json').write_text(json.dumps(dict(common=dict(path=paths))))
            (sh/'wp/WorkingPoint_test.txt').write_text('2 4 1 2 1.23 .75 8\n')
            (sh/'models/Model_BDT_pt_2_4_ct_1_2.pkl').write_bytes(b'test')
            (sh/'outputs/corrections_all.csv').write_text('label,raw,raw_err,chi2_ndf,significance\npt_2_4_ct_1_2,12,4,1.1,3\n')
            with self.assertRaisesRegex(ValueError,'1 cells incomplete'): extract(cfg,base)
            with (base/'grid_yields.csv').open() as f: a,b=csv.DictReader(f)
            self.assertEqual(float(a['Nraw']),12)
            self.assertEqual((b['status'],b['Nraw']),('incomplete',''))


if __name__=='__main__': unittest.main()
