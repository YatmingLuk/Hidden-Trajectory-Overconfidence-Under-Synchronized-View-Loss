import unittest
import numpy as np

from pmsd.neural_chain import G, by_side, fixture, n3cal, positions


class NeuralChain(unittest.TestCase):
    def test_real_legality_challenge_and_no_reference_pollution(self):
        a=fixture("p",222,8,True)
        b=fixture("p",222,8,True,True)
        np.testing.assert_array_equal(a.x,b.x)
        np.testing.assert_array_equal(a.y,b.y)
        self.assertEqual(a.inventory,b.inventory)
        self.assertEqual(set(a.inventory[0]["indices"])-{0,"sparse"},{-1,-2,-3,-4})
        self.assertEqual(set(a.inventory[1]["indices"])-{0,"sparse"},{1,2,3,4,5})
        self.assertEqual(b.reveals.shape,(8,len(G.domain),5))
        np.testing.assert_array_equal(b.reveals[:,G.domain.index(G.q)],b.reveal_baselines[:,G.domain.index(G.q)])

    def test_one_pair_per_trip_per_sign_and_padding(self):
        p=fixture("p",222,8,False)
        pred=np.zeros((len(p.x),3))
        pos=positions(pred,p,2)
        for r in p.inventory:
            q=pos[r["indices"][0]]
            self.assertAlmostEqual(q[1],r["length"]/2)
            np.testing.assert_array_equal(q[[0,2]],np.array([-2,2])+q[1])
        self.assertEqual(len(by_side(pos,p,-1)),6)
        self.assertEqual(len(by_side(pos,p,1)),6)
        self.assertEqual(n3cal(positions(pred,p),p)["exact"]["supported_trip_sides"],12)
