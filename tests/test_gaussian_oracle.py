from unittest import TestCase
from math import erf,sqrt
import numpy as np
from pmsd import gaussian_oracle as g

class TestGaussianOracle(TestCase):
    def test_posterior_null_covariance_and_pooling(self):
        _,cov=g.prior(.7)
        self.assertLess(np.max(np.abs(cov.sum(axis=1))),1e-12)
        for profile in g.NAMES:
            bs=g.noise(profile); post={}
            null={}
            for k in g.K:
                k=int(k)
                a,b,beta,v,d=g.posterior(cov,k,bs,True)
                self.assertEqual(a.sum(),len(g.D)-10)
                self.assertEqual(b.sum(),len(g.D)-10)
                self.assertAlmostEqual(v,d,places=12)
                post[k]=sqrt(v)
                a,b,beta,v,d=g.posterior(cov,k,bs,False)
                self.assertTrue(np.all(beta[len(beta)//2:]==0))
                null[k]=v
            self.assertLess(np.ptp(list(null.values())),1e-12)
            r=g.pooled_radius(post)
            p=np.mean([np.mean([erf(r/post[k]/sqrt(2)) for k in group]) for group in g.SIGN_KEYS])
            self.assertAlmostEqual(p,.90,places=13)

    def test_known_gaussian_expected_values(self):
        s=g.statistics(1.,0.)
        self.assertAlmostEqual(s[2],sqrt(2/np.pi))
        self.assertAlmostEqual(s[3],2/g.ALPHA*s[2])
