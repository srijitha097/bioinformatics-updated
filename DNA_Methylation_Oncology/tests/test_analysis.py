import unittest
import numpy as np
import pandas as pd
from acquire import validate,align
from run import panel,measure,folds
from fraction import sample,estimate

class Analysis(unittest.TestCase):
    def test_range(self):
        validate(np.array([[0.,1.]]))
        for x in [-.001,1.001]:
            with self.assertRaises(ValueError): validate(np.array([[x]]))

    def test_alignment(self):
        for values in [[2,1],[1,1]]:
            with self.assertRaises(ValueError): align([1,2],values)

    def test_imputation(self):
        x=np.arange(40.).reshape(-1,1)/40
        x[0]=np.nan
        ix,med=panel(x,np.arange(40)>19,1)
        self.assertAlmostEqual(med[0],.5)

    def draw(self,rho,f=.25):
        return sample(np.random.default_rng(7),np.full((5000,1),.1),np.full((5000,1),.9),f,500,rho,0)

    def test_mixture(self):
        for f in [0,.25,1]:
            k,u=self.draw(0,f)
            self.assertAlmostEqual((k/(k+u)).mean(),.1+.8*f,places=2)

    def test_dispersion(self):
        def variance(r):
            k,u=self.draw(r)
            return (k/(k+u)).var()
        self.assertGreater(variance(.02),5*variance(0))

    def test_rng(self):
        np.testing.assert_equal(self.draw(.01),self.draw(.01))

    def test_recovery_bounds(self):
        k=np.repeat(np.array([[0],[300],[1000]]),32,1)
        for _,x,l,h in estimate(k,1000-k,np.full(32,.1),np.full(32,.9),.01):
            np.testing.assert_allclose(x,[0,.25,1],atol=.005)
            self.assertTrue(((0<=l)&(l<=x)&(x<=h)&(h<=1)).all())

    def test_metrics(self):
        r=measure([0,0,1,1],np.array([.1,.6,.7,.8]))
        self.assertEqual((r['AUROC'],r['specificity'],r['F1']),(1,.5,.8))

    def test_partition(self):
        m=pd.read_csv('data/processed/samples.csv')
        for tr,te in folds(m):
            self.assertFalse(set(m.gender[tr])&set(m.gender[te]))
            self.assertEqual(m.tissue[te].nunique(),2)

    def test_integration(self):
        pred=pd.read_csv('results/classification/predictions.csv',index_col=0)
        self.assertEqual(pred.index.nunique(),183)
        for g in ['Male','Female']:
            sim=pd.read_csv(f'results/tumor_fraction/{g}.csv.gz')
            for key in ['normal','tumor']:
                self.assertTrue((pred.loc[sim[key],'fold']==g).all())
            self.assertTrue(sim.estimate.between(0,1).all())
