import unittest
import numpy as np
from scripts.pmsd_tampere_crossed_inputs import cross_rows

class CrossInputTests(unittest.TestCase):
    def test_only_b_columns_move_and_a_truth_stays(self):
        a=np.array([[2.,3.,1.,1.],[1.,0.,1.,0.]])
        b=np.array([[20.,4.,1.,1.],[0.,0.,0.,0.]])
        out,checks=cross_rows([({0:a},2.)],[({0:b},100.)])
        np.testing.assert_array_equal(out[0][0][0],[[2.,4.,1.,1.],[1.,0.,1.,0.]])
        self.assertEqual(out[0][1],2.)
        self.assertEqual(checks["b_flag_disagreements"],0)

    def test_cannot_silently_intersect_offset_sets(self):
        x=np.ones((22,4))
        with self.assertRaises(ValueError):
            cross_rows([({0:x,-1:x},2.)],[({0:x,1:x},3.)])

if __name__=="__main__":
    unittest.main()
