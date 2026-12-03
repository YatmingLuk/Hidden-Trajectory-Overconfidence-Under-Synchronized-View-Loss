from unittest import TestCase
import numpy as np
from pmsd import mirror_control as m
from pmsd import map_pilot as p

class TestMirrorControl(TestCase):
    def test_full_mask_bijection_and_hidden_mutation(self):
        self.assertNotEqual(m.FW[0],m.RW[0])
        for k,a in m.FW.items():
            b=m.RW[-k]
            self.assertEqual(m.reflect(a),b)
            for rev in (False,True):
                w,t=(m.RW[0],b) if rev else (m.FW[0],a)
                v=m.View(np.arange(len(m.D),dtype=float),np.arange(len(m.D),dtype=float),12.,-.5)
                x=v.a.copy(); y=v.b.copy()
                x[np.isin(m.D,w)]=1e5; y[np.isin(m.D,t)]=2e5
                np.testing.assert_array_equal(m.feature(v,k,rev),m.feature(m.View(x,y,v.chord,v.target),k,rev))

    def test_endpoint_roundoff_does_not_allow_out_of_route(self):
        s=np.array([0., 161.])
        x=np.column_stack((s,s*0.))
        speed=np.full(24,1.3)
        q=m.track(x,s,np.nextafter(s[-1]-speed.sum(),np.inf),speed)
        self.assertAlmostEqual(q[-1,0],s[-1])
        with self.assertRaises(ValueError):
            m.track(x,s,s[-1]-speed.sum()+.001,speed)

    def test_exact_evidence_pair_and_equivariance(self):
        rng=np.random.default_rng(42)
        route=p.procedural(rng);draw=p.latent(rng)
        f,r=m.pair(route,p.arc(route),draw,"informative","paired_support")
        np.testing.assert_allclose(f.a,-r.a[::-1],atol=1e-12)
        np.testing.assert_allclose(f.b,r.b[::-1],atol=1e-12)
        self.assertAlmostEqual(f.target,-r.target,places=12)
        model=(lambda z:z@np.linspace(0,.05,z.shape[-1]),[2.,2.,2.],1,1)
        stats=m.evaluate(f,r,model,True)
        np.testing.assert_allclose(stats[2,0],stats[2,1],atol=1e-12)
