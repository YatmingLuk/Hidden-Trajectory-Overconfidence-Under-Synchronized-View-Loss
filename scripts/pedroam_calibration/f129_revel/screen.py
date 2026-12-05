"""Screen only published RGB labels for temporal support, before any target scoring."""
from inventory import *
import zipfile
import numpy as np

def good(b):
 _,cx,cy,w,h=b
 return .02<cx-w/2<cx+w/2<.98 and .025<cy-h/2 and cy+h/2<.99 and w>=.07 and h>=.25

def run(path,bag_name,min_labels=8):
 con,ch,_=index(bag_name)
 beg=min(r[1] for r in ch);end=max(r[2] for r in ch)
 clock=json.loads(Path(bag_name+'-clock.json').read_text())[1]['topics']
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
 rs=[]; screened=[]
 rig=next(i for i,(topic,_) in con.items() if topic=='/vicon/event_lidar/event_lidar')
 subjects={k:next(i for i,(topic,_) in con.items() if ((f'/helmet_{n}/helmet_{n}' if bag_name=='dynamic' else f'/{n}_helmet/{n}_helmet') in topic)) for k,n in ((0,'green' if bag_name=='dynamic' else 'orange'),(1,'yellow'))}
 def indexed(lo,hi,c):
  a=beg+lo*1e9;b=beg+hi*1e9
  return sum(r[3].get(c,0) for r in ch if r[1]<b and r[2]>=a)
 for k,l in pts.items():
  t=np.sort(l)
  for center in grid:
   counts=[int(((t>=center+lo)&(t<=center+hi)).sum()) for lo,hi in spans]
   if min(counts)>=min_labels:
    row=dict(class_id=k,elapsed_center_s=float(center),label_counts=counts,rig_indexed_counts=[indexed(center+lo,center+hi,rig) for lo,hi in spans],target_indexed_near_midpoint=indexed(center-.25,center+.25,subjects[k]))
    screened.append(row)
    if min(row['rig_indexed_counts'])>0 and row['target_indexed_near_midpoint']>0:rs.append(row)
 rs.sort(key=lambda r:(-min(r['label_counts']),abs(r['elapsed_center_s']-(end-beg)/2e9),r['elapsed_center_s'],r['class_id']))
 planned=[]
 for row in rs:
  if all(abs(row['elapsed_center_s']-prev['elapsed_center_s'])>=24 for prev in planned): planned.append(row)
  if len(planned)==3:break
 return dict(rgb_frames=n_frames,identities={str(k):len(l) for k,l in pts.items()},centers_per_identity=len(grid),
             minimum_labels_each_region=min_labels,identity_centers_with_label_support=len(screened),identity_centers_also_index_supported=len(rs),ranked=rs[:12],planned_separated=planned,
             scope='camera label geometry and bag index only; no claim about LiDAR support or independent walks')
if __name__=='__main__':
 m=int(sys.argv[3]) if len(sys.argv)>3 else 8; d=run(sys.argv[1],sys.argv[2],m);Path(f'{sys.argv[2]}_label_screen_min{m}.json').write_text(json.dumps(d,indent=2,sort_keys=True)+'\n');print(d)
