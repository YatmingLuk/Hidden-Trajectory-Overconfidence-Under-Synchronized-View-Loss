import unittest

import numpy as np

from scripts.pmsd_interval_attribution import attribution, decompose


class IntervalAttributionTests(unittest.TestCase):
    def test_pure_center(self):
        x=decompose((0,1,2),(3,4,5),1)
        np.testing.assert_equal(x[:,0],[1,1,0])
        np.testing.assert_equal(x[0],x[1])
        np.testing.assert_equal(x[2],[0,0])

    def test_pure_width(self):
        x=decompose((0,2,4),(1,2,3),0.5)
        np.testing.assert_equal(x[:,0],[1,0,1])
        np.testing.assert_equal(x[0],x[2])
        np.testing.assert_equal(x[1],[0,0])

    def test_swapping_arms_changes_sign(self):
        a,b=(0,2,4),(3,4,5)
        np.testing.assert_allclose(decompose(a,b,1.5),-decompose(b,a,1.5))

    def test_asymmetric_offsets_rejected(self):
        with self.assertRaises(ValueError):
            attribution((0,2,4),{-2:(1,2,3),1:(0,2,4)},{0:1})

