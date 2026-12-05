"""Fit static floor without subject labels; contrast published pitch conventions."""
from native_preflight import *
def xyz(raw):
 p=4
 def al(n):
  nonlocal p
  p+=(4-p)%n
 def u(n):
  nonlocal p
  al(n);v=int.from_bytes(raw[p:p+n],'little');p+=n;return v
 def s():
  nonlocal p
  n=u(4);v=raw[p:p+n-1].decode();p+=n;return v
 _=u(4);_=u(4);frame=s();ht,wd,num=u(4),u(4),u(4)
 fields={}
 for _ in range(num):
  name=s();off=u(4);kind=u(1);ct=u(4);fields[name]=(off,kind,ct)
 endian,step,row,length=u(1),u(4),u(4),u(4)
 assert not endian and row==step*wd and length==row*ht
 xyz=[]
 for n in ['x','y','z']:
  off,k,ct=fields[n];assert (k,ct)==(7,1)
  xyz.append(np.ndarray((ht*wd,),dtype='<f4',buffer=raw,offset=p+off,strides=(step,)))
 return np.column_stack(xyz),frame
def plane(x):
 # Sample local downward returns, then fit near-horizontal 3-point planes.
 x=x[np.isfinite(x).all(axis=1)]; rad=np.linalg.norm(x[:,:2],axis=1)
 x=x[(rad>1)&(rad<12)]
 assert len(x)>150
 # Check whether the candidate plane is consistent with the stated 2.17 m
 # sensor mount, not merely a level tabletop at a different height.
 z_by_pitch={}
 for angle in (0,15,-15):
  t=np.deg2rad(angle);z=-x[:,0]*np.sin(t)+x[:,2]*np.cos(t)
  z_by_pitch[str(angle)]=int(np.sum(abs(z+2.17)<=.07))
 x=x[x[:,2]<-.30]
 rng=np.random.default_rng(131)
 if len(x)>8000:x=x[rng.choice(len(x),8000,replace=False)]
 best=None
 for _ in range(750):
  a,b,c=x[rng.choice(len(x),3,replace=False)]
  n=np.cross(b-a,c-a);norm=np.linalg.norm(n)
  if norm<.1:continue
  n=n/norm
  if n[2]<0:n=-n
  if n[2]<.90:continue
  hit=abs(x@n-a@n)<=.03
  if best is None or hit.sum()>best.sum():best=hit
 assert best is not None
 y=x[best];pos=y.mean(axis=0)
 _,_,vh=np.linalg.svd(y-pos,full_matrices=False)
 n=vh[-1];n=n*np.sign(n[2]);err=abs((y-pos)@n)
 def tilt(x):return float(np.degrees(np.arccos(np.clip(abs(x[2]),0,1))))
 d=np.deg2rad(15);rot=np.array([[np.cos(d),0,np.sin(d)],[0,1,0],[-np.sin(d),0,np.cos(d)]])
 return dict(eligible_points=len(x),inliers=int(best.sum()),centroid_height_m=float(pos[2]),residual_p95_m=float(np.percentile(err,95)),raw_tilt_deg=tilt(n),near_mount_height_counts_by_pitch=z_by_pitch,plus_15_deg_y_tilt_deg=tilt(rot@n),minus_15_deg_y_tilt_deg=tilt(rot.T@n))
def run():
 s=scan(46);con,ch,_,_,_=s.summary();ans=[]
 for j in [0,250]:
  c=ch[j]
  for op,b in records(s.chunk(c)):
   if op!=5:continue
   key,seq,log,pub=struct.unpack_from('<HIQQ',b)
   if con[key]['topic']!='/grs/rslidar_points':continue
   cloud,frame=xyz(b[22:]);ans.append(dict(chunk=j,frame=frame,**plane(cloud)));break
 return ans
if __name__=='__main__':
 a=run();pathlib.Path('F131_floor.json').write_text(json.dumps(a,indent=2,sort_keys=True)+'\n');print(a)
