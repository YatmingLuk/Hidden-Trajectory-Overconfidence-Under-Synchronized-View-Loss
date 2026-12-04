import unittest
import numpy as np

from scripts.pmsd_real_neural_pilot import predict, train, transform


class RealNeuralPilot(unittest.TestCase):
    def test_mask_only_preserves_flags(self):
        x=np.array([[2.,3.,1.,1.],[0.,0.,0.,0.]])
        np.testing.assert_array_equal(transform(x,"mask_only").reshape(-1,4),
                                      [[.4,0.,1.,1.],[0.,0.,0.,0.]])

    def test_fit_is_deterministic_and_a_only_is_invariant(self):
        x=np.ones((22,4))
        y=x.copy()
        y[0,[1,3]]=0.
        z=x.copy()
        z[-1,[1,3]]=0.
        rows=[({0:x,-1:y,1:z},2.)]
        a=train({"fixture":rows},"a_only")
        self.assertEqual(a,train({"fixture":rows},"a_only"))
        self.assertTrue(np.isfinite(a["training_pinball_m"]))
        out=predict(rows,"a_only",a["parameters"])[0][0]
        self.assertEqual(out[0],out[-1])
        self.assertEqual(out[0],out[1])
