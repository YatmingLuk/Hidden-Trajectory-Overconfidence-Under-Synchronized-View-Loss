import unittest

import numpy as np

from scripts.pmsd_exchanged_inertial_signal import intervene


class ExchangedSignalTests(unittest.TestCase):
    def test_only_newly_visible_values_are_replaced(self):
        def arm(vals):
            b=np.asarray(vals,dtype=float)
            return np.column_stack((np.arange(len(b)),b,np.ones(len(b)),b!=0))
        x={0:arm([1,3,0,0,9]),-1:arm([1,3,40,0,0]),1:arm([1,3,0,80,0])}
        value, out=intervene(x,1)
        self.assertEqual(value,2)
        for n,k in ((-1,2),(1,3)):
            dest,observed=out[n]
            np.testing.assert_array_equal(dest[:,[0,2,3]],x[n][:,[0,2,3]])
            self.assertEqual(observed[0],x[n][k,1])
            self.assertEqual(dest[k,1],2)
            np.testing.assert_array_equal(np.delete(dest,k,axis=0),np.delete(x[n],k,axis=0))

    def test_no_common_visible_cells_abstains(self):
        def arm(i):
            a=np.zeros((3,4)); a[i,1]=1; a[i,3]=1
            return a
        self.assertIsNone(intervene({0:arm(0),-1:arm(1),1:arm(2)},1))
