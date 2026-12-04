import unittest

import numpy as np

from scripts.pmsd_bidirectional_inertial_exchange import sync_edit


class BidirectionalExchangeTests(unittest.TestCase):
    def test_sync_changes_only_values_removed_from_the_other_arm(self):
        x0=np.array([[1,3,1,1],[2,5,1,1],[3,0,1,0],[4,0,0,0]])
        x1=np.array([[1,3,1,1],[2,0,1,0],[3,9,1,1],[4,0,0,0]])
        expected=x0.copy()
        expected[1,1]=7
        np.testing.assert_array_equal(sync_edit(x0,x1,7),expected)
        self.assertEqual(x0[1,1],5)

    def test_empty_withdrawal_is_rejected(self):
        x=np.array([[1,2,1,1]])
        with self.assertRaises(ValueError):
            sync_edit(x,x,7)
