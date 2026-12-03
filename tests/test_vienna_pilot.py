from datetime import datetime, timedelta, timezone
from unittest import TestCase
import numpy as np
from pmsd.tampere import NS
from scripts.vienna_pilot import qualify_clock, windows

class TestViennaPilot(TestCase):
    def test_same_named_session_disambiguates_daylight_time(self):
        start=datetime(2026,9,22,11,28,55)
        local=[start+timedelta(seconds=i) for i in range(240)]
        utc0=int(datetime(2026,9,22,9,28,55,tzinfo=timezone.utc).timestamp())*NS
        opts,chosen=qualify_clock(utc0+np.arange(240,dtype=np.int64)*NS,local)
        self.assertEqual(chosen,"Vienna_civil_local_time")
        self.assertEqual(opts[chosen][1:],(240,240))
        self.assertEqual(opts["literal_CET_UTC_plus_1"][1:],(0,0))

    def test_code_only_midpoint_excluded_under_fixed_gate(self):
        r=np.arange(80,dtype=np.int64)*NS
        loc=np.column_stack((np.arange(80,dtype=float),np.zeros(80)))
        q=np.full(80,"Fixed RTK")
        q[43]="Code RTK"
        loose,_=windows(r,r,r,loc,q,(0,int(r[-1])),False)
        strict,_=windows(r,r,r,loc,q,(0,int(r[-1])),True)
        self.assertEqual(loose["eligible"],2)
        self.assertEqual(strict["eligible"],1)
        self.assertEqual(strict["code_reference_touch"],1)
