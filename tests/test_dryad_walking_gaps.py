import unittest
import numpy as np

from scripts.dryad_walking_gaps import bring_to_clock, intersections, joint_windows, per_stream


class DryadGaps(unittest.TestCase):
    def test_distinct_physical_overlap_vs_repeated_windows(self):
        g=np.array([0,24001,25000])
        a=np.array([0,25000])
        w=joint_windows(g,a,0,25000)
        self.assertGreater(w["1000"]["joint_empty"],1)
        self.assertEqual(w["24000"]["joint_empty"],1)
        self.assertEqual(intersections(g,a,0,25000)["at_least_1s"],1)

    def test_no_shared_bracket_or_end_extrapolation(self):
        g=np.array([5_000,5_500])
        a=np.array([6_000,6_900])
        self.assertEqual(joint_windows(g,a,0,24000)["1000"]["windows"],0)
        self.assertEqual(per_stream(np.array([0,6000,13000,26000]),0,14000,6000)["gaps"],1)

    def test_app_clock_transform(self):
        x=np.array([-10,0,1005])
        np.testing.assert_array_equal(bring_to_clock(x,"testStart",1000),[990,1000,2005])
        np.testing.assert_array_equal(bring_to_clock(x,"signalStart",1000),x)
