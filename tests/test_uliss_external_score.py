import unittest
import numpy as np
from pmsd.uliss import SEC
from scripts.uliss_external_score import alignment


class ULISSAlignmentTest(unittest.TestCase):
    def test_fit_only_startup_and_reject_rotated_walking(self):
        g=np.arange(80,dtype=np.int64)*SEC
        foot=np.column_stack((np.maximum(np.arange(80)-40,0),np.zeros(80)))
        observed=foot+[2,8]
        a=np.arange(160,dtype=np.int64)*SEC//2
        acc=np.tile([0.,0.,9.8],(len(a),1))
        x,details=alignment(g,observed,a,acc,g,foot,0)
        self.assertEqual(details["gate"],"pass")
        np.testing.assert_equal(x,observed)
        holdout_changed=observed.copy()
        holdout_changed[20:40]=observed[20:40]+[3,0]
        x,details=alignment(g,holdout_changed,a,acc,g,foot,0)
        self.assertEqual(details["gate"],"pass")
        np.testing.assert_equal(x,observed)
        x,details=alignment(g,observed,a,acc,g,foot[:,::-1],0)
        self.assertIsNone(x)
        self.assertIn("walking_holdout_geometry",details["gate"])
