import tempfile, unittest
from pathlib import Path
from pmsd.tampere import phone,reference,brackets,NS

class TestTampere(unittest.TestCase):
    def test_clock_alignment_uses_event_not_log_utc(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'phone.txt'; ref=root/'ref.pos'
            start=1691738343000
            fix=[f'Fix,gps,61.45,23.85,180,0,5,0,{start+i*1000},0,0,{i*NS},0,0' for i in range(101)]
            acc=[f'ACC,{start+i*1000+1280},{i*NS},1,2,3,0' for i in range(101)]
            p.write_text('\n'.join(fix+acc))
            gps,_,imu,res,logged_minus,logged=phone(p)
            self.assertListEqual(gps.tolist(),imu.tolist())
            self.assertEqual(int(res.max()),0)
            self.assertEqual(int(logged_minus[0]),1_280_000_000)
            self.assertEqual(int(logged[0]-imu[0]),1_280_000_000)
            hdr='%  GPST latitude(deg) longitude(deg) height(m) Q ns sdn(m) sde(m)\n'
            from datetime import datetime,timezone
            ref.write_text(hdr+'\n'.join(datetime.fromtimestamp(start/1000+i+18,timezone.utc).strftime('%Y/%m/%d %H:%M:%S.000')+' 61.45 23.85 180 1 12 0.01 0.01' for i in range(101)))
            t,_,q=reference(ref)
            self.assertListEqual(t.tolist(),gps.tolist())
            self.assertEqual(brackets(t,t[0]+NS//2,NS),(0,1))
            self.assertIsNone(brackets(t,t[0]+NS//2,NS//2))
