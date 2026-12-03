import io, struct, unittest
from pmsd.ros1_extract import extract,BAGMAGIC

s=lambda x:struct.pack('<I',x)
t=lambda a,b:struct.pack('<II',a,b)
def fs(**vals):
    aa=[k.encode()+b'='+v for k,v in vals.items()]
    return b''.join(s(len(x))+x for x in aa)
def rec(data,**kv):
    h=fs(**kv);return s(len(h))+h+s(len(data))+data

def connection(k,topic,ty):
    return rec(fs(type=ty),op=b'\x07',conn=s(k),topic=topic)

class TestROS(unittest.TestCase):
    def test_valid_fix_and_imu_two_clocks(self):
        gh=s(3)+t(100,400)+s(4)+b'gnss'
        good=gh+struct.pack('<bHddd9dB',0,1,48.,2.,10.,*([0.]*9),0)
        bad=gh+struct.pack('<bHddd9dB',-1,1,48.,2.,10.,*([0.]*9),0)
        im=s(1)+t(100,800)+s(3)+b'imu'+struct.pack('<37d',*range(37))
        records=(connection(1,b'/gnss0',b'sensor_msgs/NavSatFix')+connection(2,b'/imu0',b'sensor_msgs/Imu')
                 +rec(good,op=b'\x02',conn=s(1),time=t(100,900))
                 +rec(bad,op=b'\x02',conn=s(1),time=t(100,950))
                 +rec(im,op=b'\x02',conn=s(2),time=t(101,100)))
        bag=BAGMAGIC+rec(records,op=b'\x05',compression=b'none',size=s(len(records)))
        d,ss=extract(io.BytesIO(bag))
        self.assertEqual(d['/gnss0'],[(100000000400,100000000900,48.,2.,10.)])
        self.assertEqual(d['/imu0'],[(100000000800,101000000100,13.,14.,15.,25.,26.,27.)])
        self.assertEqual(ss['excluded'],{'invalid_navsat':1})
        self.assertEqual(ss['chunks'],1)
        with self.assertRaises(EOFError):extract(io.BytesIO(bag[:-2]))
        self.assertEqual(extract(io.BytesIO(bag[:-2]),partial=True)[1]['chunks'],0)
