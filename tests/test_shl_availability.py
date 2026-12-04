import unittest
from tempfile import TemporaryDirectory
from pathlib import Path

from scripts.shl_availability import event, occupancy, snapshot, streams


class SHLAvailability(unittest.TestCase):
    def test_zero_sat_rows_are_not_reception(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            (p/"Hand_Location.txt").write_text("1000 0 0 4 50 -1 0\n")
            (p/"Hand_GPS.txt").write_text("1000 0 0 0\n2000 0 0 12 22 44 80 1\n")
            rows=streams(p)
            self.assertEqual(rows["sat_callback"].tolist(),[1000,2000])
            self.assertEqual(rows["sat_positive"].tolist(),[2000])

    def test_bracket_and_activity_boundary(self):
        import numpy as np
        t=np.array([0,25000,60000])
        self.assertIsNone(snapshot(t,10000))
        self.assertEqual(snapshot(t,42000),dict(inside_arrivals=0,centre_interarrival_s=35.))
        z=occupancy([(100,2150,2)],2,np.array([0,200,1050,2050,3000]))
        self.assertEqual(z["supported_full_seconds"],1)
        self.assertEqual(z["seconds_with_arrival"],1)
        self.assertEqual(event([(0,1000,2),(1000,5000,0),(5000,9000,8)],2,-1,True),5000)
        self.assertIsNone(event([(0,1000,2),(1000,5000,0),(5000,9000,8)],2,-1,False))
