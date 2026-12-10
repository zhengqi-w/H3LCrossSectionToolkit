import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
import yaml

from CodeSpace.CrossSection.pipeline import expand_grid, load_config, make_native, planned_cells
from CodeSpace.CrossSection.response import axis, exposure, fold, profile, wp_table


class WorkflowTest(unittest.TestCase):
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


if __name__=='__main__': unittest.main()
