from dataclasses import replace
from fractions import Fraction
import unittest

from pmsd.decision_kernel import Bounds, EndpointKNN, calibration, demo, interpolation_residuals, quantile, s9


class DecisionKernel(unittest.TestCase):
    def test_sparse_sign_calibration_differs(self):
        d=demo()
        self.assertEqual(d["mixed_sign_calibration_exact"]["adjustment"],10)
        self.assertEqual(d["mixed_sign_calibration_legacy"]["adjustment"],0)
        low=(0,0,0); high=(10,10,10)
        trips=[(0,low,{1:low}) for _ in range(9)]+[(0,high,{-1:high,1:high,2:high,3:high})]
        self.assertEqual(calibration(trips),d["mixed_sign_calibration_exact"])
        self.assertIsNone(calibration([(0,low,{})])["adjustment"])
        with self.assertRaises(ValueError):
            calibration([(0,low,{0:low})])

    def test_ecdf_tie_does_not_use_later_score(self):
        self.assertEqual(quantile([(0,Fraction(9,10)),(10,Fraction(1,10))],.9),0)

    def test_endpoint_only_and_calibration_lineage_conventions(self):
        model=EndpointKNN.fit([("b",10,10,2),("a",10,20,6)],1)
        self.assertEqual(model.predict(10,15),(6,6,6))
        self.assertEqual(model.predict(100,15),model.predict(10,15))
        self.assertEqual(interpolation_residuals([("a",10,4),("b",10,7)]),(-1,-1,2))
        with self.assertRaises(ValueError):
            interpolation_residuals([("a",10,4),("a",10,7)])

    def test_support_falsification_and_ties(self):
        threshold=dict(eps_c=.1,eps_e=.05,w_floor=.2,e_floor=.1)
        b=Bounds((-.30,-.11),(.06,.08),(.3,.4),(.11,.15),(-.4,-.1))
        self.assertEqual(s9(b,**threshold),"joint_prediction_supported")
        self.assertEqual(s9(Bounds((.12,.18)),**threshold),"meaningful_coverage_drop_falsified")
        for changes in (dict(delta_c=(-.3,-.1)),dict(delta_e=(.05,.08)),dict(w_offset=(.2,.4)),
                        dict(e_offset=(.1,.15)),dict(cross_product=(-.4,0)),dict(w_offset=None)):
            self.assertEqual(s9(replace(b,**changes),**threshold),"inconclusive")
        self.assertEqual(s9(Bounds((-.1,.18)),**threshold),"inconclusive")
