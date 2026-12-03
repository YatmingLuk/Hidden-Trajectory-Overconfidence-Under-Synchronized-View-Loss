from unittest import TestCase
import numpy as np
from pmsd import map_pilot as p


class TestMapPilot(TestCase):
    def test_hidden_mutation_and_same_velocity_on_equal_arcs(self):
        rr=np.random.default_rng(3)
        path=p.procedural(rr)
        s=p.arc(path)
        line=np.array([[0.,0.],[s[-1],0.]])
        v=p.latent(rr)
        tr=p.trajectory(path,s,v)
        flat=p.trajectory(line,p.arc(line),v)
        self.assertIsNotNone(tr)
        self.assertIsNotNone(flat)
        a,b,y,c=p.views(tr,v,"informative")
        ax,bx,_,_=p.views(flat,v,"informative")
        # Differences are exact shifts by each endpoint-based centering term.
        self.assertTrue(np.allclose([bx[int(j)][0][0]-b[int(j)][0][0] for j in p.D],
                                    (c-flat[1])/24))
        for k in p.K:
            aa={j:([(-999.,)] if j in p.W else z) for j,z in a.items()}
            bb={j:([(999.,)] if j in p.MASKS[k] else z) for j,z in b.items()}
            for expected,got in zip(p.features(a,b,k,c),p.features(aa,bb,k,c)):
                np.testing.assert_array_equal(got,expected)
            self.assertIn(p.G.q,p.MASKS[k])

    def test_scores_conformal_and_exact_invariance(self):
        self.assertEqual(p.half_width(np.arange(10.)),9.)
        rng=np.random.default_rng(4)
        path=p.procedural(rng); v=p.latent(rng)
        tr=p.trajectory(path,p.arc(path),v)
        model=(lambda x:0., lambda x:np.sum(x,axis=1)*.01, [2.,2.,2.])
        result=p.evaluate(tr,v,"null",model)
        np.testing.assert_array_equal(result[:2,0], result[:2,1])
        np.testing.assert_array_equal(result[:2,0], result[:2,2])
