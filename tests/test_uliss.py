import struct,tempfile,unittest
from pathlib import Path
from pmsd.uliss import position_records,ubx_messages

def frame(cls,kind,p):
    b=struct.pack('<BBH',cls,kind,len(p))+p
    a=c=0
    for x in b:
        a=(a+x)&255;c=(c+a)&255
    return b'\xb5\x62'+b+bytes((a,c))

class TestULISS(unittest.TestCase):
    def test_position_validity_and_duplicate(self):
        p=bytearray(92); struct.pack_into('<I',p,0,1000)
        p[20]=3;p[21]=1
        struct.pack_into('<iiiiI',p,24,-4000000,470000000,0,0,1200)
        a=frame(1,7,p)
        p[21]=0; bad=frame(1,7,p)
        broken=a[:-1]+bytes((a[-1]^1,))
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'test.ubx';f.write_bytes(b'x'+broken+a+a+bad)
            points,msgs,duplicates=position_records(f)
        self.assertEqual(points,{1000000000:(47.,-.4,1.2)})
        self.assertEqual(msgs['01/07'],3)
        self.assertEqual(duplicates,1)
