"""Blind REveL support audit; subject poses are not read."""
from motion import *
import zipfile
def sess(center_s=None):
 con,ch,p=index('static')
 beg=min(r[1] for r in ch);end=max(r[2] for r in ch);mid=(beg+end)//2
 if center_s is not None:mid=beg+round(center_s*1e9)
 i=next(i for i,r in enumerate(ch) if r[2]>mid-13*10**9);j=next(i for i,r in enumerate(ch) if r[1]>mid+13*10**9)
 a,b=ch[i][0],ch[j][0]
 cuts=[a]+list(range(a+20_000_000,b,20_000_000))+[b]
 stream=io.BytesIO(b"".join(get('static',q,w) for q,w in zip(cuts,cuts[1:])))
 return con,stream,mid,beg,a,b
def select(sidecars,center_s=None):
 con,stream,mid,beg,a,b=sess(center_s)
 clk=json.loads(Path('static-clock.json').read_text())[1]['topics']
 # Vicon receive offset cancels when coordinates are later scored in the same
 # corrected time. Hold all timestamps in local host nominal-time coordinates.
 ld=int(round(clk['/bf_lidar/imu']['bag_minus_header_ms'][2]*1e6))
 dv=int(round(clk['/dvs/imu']['bag_minus_header_ms'][2]*1e6))
 need=set(['/bf_lidar/points_raw','/dvs/image_raw','/vicon/event_lidar/event_lidar'])
 clouds=[];labels=[]
 rig=[]
 labfile=Path(sidecars)/'revel-labels.zip'
 with zipfile.ZipFile(labfile) as z:
  n=set(z.namelist())
  for h,d in records(stream):
   if h[b'op']!=b'\x05':continue
   assert h[b'compression']==b'none'
   for q,v in records(io.BytesIO(d)):
    if q[b'op']!=b'\x02':continue
    k=con[u32(q[b'conn'])][0]
    if k not in need:continue
    t=ros_time(v,4);bag=ros_time(q[b'time'])
    if k=='/dvs/image_raw':
     f=f"labels/{t}.txt"
     if f in n:
      labs=[list(map(float,r.split())) for r in z.read(f).decode().splitlines() if r.strip()]
      labels.append([t+dv,labs,t])
     else: labels.append([t+dv,[],t])
    if k=='/bf_lidar/points_raw':clouds.append([t+ld,v,t,bag])
    if k=='/vicon/event_lidar/event_lidar':
     l=16+u32(v,12); l+=4+u32(v,l)
     rig.append([t,list(struct.unpack_from('<7d',v,l))])
 return clouds,labels,rig,mid,beg,(a,b)
if __name__=='__main__':
 clouds,labels,rig,mid,beg,byte=select(sys.argv[1])
 print('mid', (mid-beg)/1e9, 'clouds',len(clouds),'image',len(labels),'rig',len(rig))
 for ss in [-12,-4,4,12]:
  target=mid+ss*10**9
  near=min(clouds,key=lambda c:abs(c[0]-target))
  l0=min(labels,key=lambda c:abs(c[0]-near[0]))
  print(ss,(near[0]-target)/1e6,(l0[0]-near[0])/1e6,l0[1],sum(bool(l[1]) for l in labels if abs(l[0]-target)<=500e6))
 p=clouds[0][1]; o=16+u32(p,12);H,W,n=struct.unpack_from('<III',p,o);o+=12
 names=[]
 for _ in range(n):
  nn=u32(p,o);o+=4;name=p[o:o+nn].decode();o+=nn
  off,kind,num=struct.unpack_from('<IBI',p,o);o+=9
  names.append((name,off,kind,num))
 print('schema',H,W,n,names,struct.unpack_from('<BIII',p,o))
