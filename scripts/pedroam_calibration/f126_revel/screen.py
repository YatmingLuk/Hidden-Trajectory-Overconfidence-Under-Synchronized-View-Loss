"""Screen only published RGB labels for temporal support, before any target scoring."""
from inventory import *
import zipfile
import numpy as np

def good(b):
 _,cx,cy,w,h=b
 return .02<cx-w/2<cx+w/2<.98 and .025<cy-h/2 and cy+h/2<.99 and w>=.07 and h>=.25

def run(path):
 _,ch,_=index('static')
 beg=min(r[1] for r in ch);end=max(r[2] for r in ch)
 clock=json.loads(Path('static-clock.json').read_text())[1]['topics']
 dv=int(round(clock['/dvs/imu']['bag_minus_header_ms'][2]*1e6))
 pts={0:[],1:[]};n_frames=0
 with zipfile.ZipFile(path) as z:
  for m in z.namelist():
   if not m.endswith('.txt'):continue
   t=(int(Path(m).stem)+dv-beg)/1e9
   if not 0<=t<=(end-beg)/1e9:continue
   rows=[list(map(float,r.split())) for r in z.read(m).decode().splitlines() if r.strip()];n_frames+=1
   for k in (0,1):
    bs=[b for b in rows if b[0]==k]
    if len(bs)==1 and good(bs[0]):pts[k].append(t)
 grid=np.arange(13,int((end-beg)/1e9)-12,.5)
 spans=[(-12,-11.35),(-4.65,-3.35),(3.35,4.65),(11.35,12)]
 rs=[]
 for k,l in pts.items():
  t=np.sort(l)
  for center in grid:
   counts=[int(((t>=center+lo)&(t<=center+hi)).sum()) for lo,hi in spans]
   if min(counts)>=8:rs.append(dict(class_id=k,elapsed_center_s=float(center),label_counts=counts))
 rs.sort(key=lambda r:(abs(r['elapsed_center_s']-(end-beg)/2e9),-min(r['label_counts']),r['elapsed_center_s'],r['class_id']))
 return dict(rgb_frames=n_frames,identities={str(k):len(l) for k,l in pts.items()},centers_per_identity=len(grid),
             identity_centers_with_eight_labels_each_region=len(rs),nearest=rs[:8],
             scope='camera label geometry only; no claim about LiDAR support or independent walks')
if __name__=='__main__':
 d=run(sys.argv[1]);Path('F126_label_screen.json').write_text(json.dumps(d,indent=2,sort_keys=True)+'\n');print(d)
