import struct
import tempfile
import unittest
import zlib
from pathlib import Path

from scripts.nantes_clock_followup import GPS_START, LEAP, WEEK, hardware, rx_packets


class NantesClock(unittest.TestCase):
    def test_binary_crc_and_week(self):
        h=bytearray(28)
        h[:4]=b"\xaa\x44\x12\x1c"
        struct.pack_into("<H",h,4,42)
        struct.pack_into("<H",h,8,8)
        h[13]=160
        struct.pack_into("<HI",h,14,2,1000)
        body=b"12345678"
        msg=bytes(h)+body
        add=struct.pack("<I",zlib.crc32(msg,0xffffffff)^0xffffffff)
        self.assertEqual(list(rx_packets(b"skip"+msg+add)),[(42,160,GPS_START+2*WEEK+1000,body)])
        self.assertEqual(list(rx_packets(msg+bytes(4))),[])

    def test_hardware_uses_exact_signed_long_and_unique_epochs(self):
        full=-1_390_000_000_123_456_789
        make=lambda t,dt: ",".join(map(str,[
            "Raw",GPS_START+(t-full)//1000000-LEAP+dt,t,"","",full,"0","","","",0]))
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"raw"
            p.write_text("\n".join(make(i*1000000000,0) for i in range(31) for _ in range(5)))
            out=hardware(p)
            self.assertEqual(out["epochs"],31)
            self.assertTrue(out["passes"])
            p.write_text("\n".join(make(i*1000000000,10000) for i in range(31)))
            self.assertFalse(hardware(p)["passes"])
