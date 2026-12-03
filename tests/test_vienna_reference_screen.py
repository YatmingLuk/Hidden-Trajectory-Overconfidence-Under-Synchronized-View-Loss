from unittest import TestCase
import numpy as np

from pmsd.tampere import NS
from scripts.vienna_reference_screen import bounds_and_roles, cases
from scripts.vienna_winter import PHASE,CODE

class TestReferenceScreen(TestCase):
    def test_timelabel_sensitivity_rejects_borderline_window(self):
        n=151
        t=np.arange(n,dtype=np.int64)*NS
        xy=np.column_stack((np.arange(n,dtype=float),np.zeros(n)))
        q=np.full(n,PHASE)
        c=np.full(n,.01)
        q[42]=CODE
        r=bounds_and_roles(t,xy,q,c)
        self.assertEqual(r["attempted"],4)
        self.assertEqual(r["phase_cq_geometry"],4)
        self.assertEqual(r["stable_pm1s"],3)
        stopped=bounds_and_roles(t,xy*0,q,c)
        self.assertEqual(stopped["stable_pm1s"],0)

    def test_match_canonical_paths_and_exclude_other_phone(self):
        p="collected_data/16_12_2025/dataset_11/"
        files=[p+"description11.txt",p+"rover_trajectory_data/dataset_11_trajectory.txt",
               p+"Pixel_9a/gnss_log_x.txt"]
        a=cases([dict(name=n,cbytes=4) for n in files])["11"]
        self.assertEqual(a["date"],"16_12_2025")
        self.assertIn("ref",a)
        self.assertNotIn("phone",a)
