import unittest

import numpy as np

from scripts.nantes_ppk_admission import nearest, tod_ms, ref_rows, ReferenceDisagreement, window_counts


def nmea(t):
    text=f"GPGGA,{t},0100.0000,N,00100.0000,E,4,09,1.0,0,M,0,M,,"
    ck=0
    for c in text:
        ck ^= ord(c)
    return f"${text}*{ck:02X}"


def gpx(second):
    return (f'<gpx xmlns="http://www.topografix.com/GPX/1/1"><trk><trkseg>'
            f'<trkpt lat="1" lon="1"><time>2024-03-19T 9:00:{second:02}Z</time></trkpt>'
            f'<trkpt lat="1" lon="1"><time>2024-03-19T 9:00:{second+1:02}Z</time></trkpt>'
            '</trkseg></trk></gpx>').encode()


class NantesReference(unittest.TestCase):
    def test_checksum_utc_and_bad_offset(self):
        gga="\n".join(nmea(t) for t in ("090000.00","090001.00")).encode()
        t,_,v=ref_rows(gga,gpx(0))
        self.assertEqual(v["space_padded_gpx_hour_rows"],2)
        self.assertEqual(v["export_time_max_abs_delta_ms"],0)
        self.assertEqual(t[1]-t[0],1000)
        with self.assertRaises(ReferenceDisagreement) as c:
            ref_rows(gga,gpx(18))
        self.assertEqual(c.exception.args[0]["export_time_delta_unique_ms"],{-18000:2})
        with self.assertRaises(ValueError):
            ref_rows(gga[:-2]+b"xx",gpx(0))

    def test_time_gate_and_budget_require_center(self):
        g=np.arange(-3000,28000,1000)
        a=np.arange(-3000,28000,20)
        r=np.arange(-3000,28000,200)
        v=window_counts(0,24000,g,a,r)
        self.assertEqual(v["paired_ref_all_three"],1)
        v=window_counts(0,24000,g[g!=12000],a,r)
        self.assertEqual(v["exact_budget"],0)
        v=window_counts(0,24000,g,a,r[r<24000])
        self.assertEqual(v["paired_ref_shift_1000_ms"],0)

    def test_time_nearest(self):
        self.assertEqual(tod_ms("090005.25"),32405250)
        with self.assertRaises(ValueError):
            tod_ms("240005.25")
        ix,d=nearest(np.array([0,200]),np.array([-100,100,101,300]))
        np.testing.assert_array_equal(ix,[0,0,1,1])
        np.testing.assert_array_equal(d,[100,100,99,100])
