import unittest

import numpy as np

from pmsd.uliss import SEC
from scripts.uliss_moving_score import moving_align


class MovingAlignment(unittest.TestCase):
    def setUp(self):
        self.t=np.arange(80,dtype=np.int64)*SEC
        self.q=np.column_stack((np.arange(80,dtype=float),np.zeros(80)))
        self.acc=np.tile([0.,0.,9.8],(80,1))

    def align(self,p,q=None):
        return moving_align(self.t,p,self.t,self.acc,self.t,self.q if q is None else q,0)

    def test_score_epochs_never_used_to_fit_translation(self):
        p=self.q+[10.,-8.]
        expected=p.copy()
        p[64:]+=10000.
        registered,d=self.align(p)
        self.assertEqual(d["gate"],"pass")
        np.testing.assert_array_equal(registered,expected)
        p[20:40]+=[0.,6.]
        registered,d=self.align(p)
        self.assertIsNone(registered)
        self.assertIn("holdout_1_translation_instability",d["gate"])

    def test_axis_reversal_is_not_rescued(self):
        registered,d=self.align(self.q,self.q*[-1.,1.])
        self.assertIsNone(registered)
        self.assertLess(d["holdouts"][0]["paired_displacement_cosine"],0)
        self.assertIn("holdout_2_relative_displacement",d["gate"])
