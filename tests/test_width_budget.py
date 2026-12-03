from unittest import TestCase
import numpy as np
from pmsd import width_budget as p

class TestWidthBudget(TestCase):
    def test_budget_normalizes_to_pooled_without_hiding_tradeoff(self):
        t=np.arange(1,65)
        s=np.repeat([0,-1,1],64)
        a,c=p.radii(np.r_[t,t*2,t*3],s)
        self.assertEqual(c,[64,64,64])
        self.assertAlmostEqual((a@p.WEIGHT)[0],(a@p.WEIGHT)[2])
        self.assertGreater(a[2,p.GROUPS[2][0]],a[0,0])
        self.assertLess(a[2,0],a[0,0])

    def test_bad_labels_and_no_finite_group_rejected(self):
        with self.assertRaises(ValueError):
            p.radii(np.ones(30),np.full(30,2))
        with self.assertRaises(ValueError):
            p.radii(np.ones(30),np.zeros(30))
