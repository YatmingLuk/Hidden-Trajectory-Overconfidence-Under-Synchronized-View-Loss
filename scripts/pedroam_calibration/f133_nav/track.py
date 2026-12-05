"""Conservative source-only continuation of one anonymous onboard LiDAR seed."""
from native_preflight import *
from floor import xyz
from align import fit_mat,transform
from scipy.spatial import cKDTree
from scipy.ndimage import label
import numpy as np,os
from pathlib import Path
def navbuf(indir):
 os.chdir(indir);s=scan(46);con,ch,_,st,_=s.summary()
 lo=st['first']+5*10**9;hi=lo+24*10**9
 pick=[x for x in ch if x['start_ns']<hi and x['end_ns']>=lo]
 start=pick[0]['byte_start'];end=pick[-1]['byte_start']+pick[-1]['chunk_bytes'];cuts=[start]+list(range(start+16000000,end,16000000))+[end]
 buf=b''.join(s.get(p,q) for p,q in zip(cuts,cuts[1:]));return con,pick,start,buf,st['first']
def payloads(cache,topic):
 con,pick,start,buf,first=cache
 for v in pick:
  i=v['byte_start']-start
  for op,m in records(dec(buf[i:i+v['chunk_bytes']],v)):
   if op!=5:continue
   ch,_,log,_=struct.unpack_from('<HIQQ',m)
   if con[ch]['topic']==topic and first+5e9<=log<first+29e9:yield log,m[22:]
def m_pose(a,md,t):
 rr=np.eye(4)
 for k in [('map','odom'),('odom','base_link'),('base_link','robot_rslidar')]:
  q=md[k];v=fit_mat(a[q+'_ns'],a[q],t)
  if v is None or v[1]>130:return None
  rr=rr@v[0]
 return rr
def candidates(x,pred,bg):
 x=x[(x[:,2]>.22)&(x[:,2]<1.72)&(np.linalg.norm(x[:,:2]-pred,axis=1)<1.2)]
 if not len(x):return []
 x=x[bg.query(x)[0]>.145]
 if not len(x):return []
 o=np.floor((x[:,:2]-pred)/.115).astype(int)+12
 idx=(o[:,0]>=0)&(o[:,0]<25)&(o[:,1]>=0)&(o[:,1]<25);x=x[idx];o=o[idx]
 grid=np.zeros((25,25),int);np.add.at(grid,(o[:,0],o[:,1]),1)
 labs,n=label(grid>=2,structure=np.ones((3,3)))
 out=[]
 for j in range(1,n+1):
  c=x[labs[o[:,0],o[:,1]]==j]
  if len(c)<18:continue
  if np.sum(c[:,2]>.83)<4 or np.sum(c[:,2]<.67)<4:continue
  cx=np.median(c,axis=0)[:2]
  spread=np.quantile(np.linalg.norm(c[:,:2]-cx,axis=1),.90)
  if not .06<spread<.55:continue
  dist=np.linalg.norm(cx-pred)
  out.append(dict(xy=cx,dist=float(dist),spread=float(spread),n=len(c),cost=float(dist+.32*max(0,spread-.20))))
 return sorted(out,key=lambda z:z['cost'])
def run(indir,struct,seed,output):
 a=np.load(struct);md={tuple(v):k for k,v in json.loads(str(a['metadata'])).items()}
 o=json.loads(Path(seed).read_bytes()); ts=o['seed_t_ns']; xx=o['seed_xy_m']
 hist=[(int(t),np.asarray(x)) for t,x in zip(ts,xx)]
 # Build a conservative recurring occupancy from all 23 robot structural slices.
 # This is a retrospective *source-only* pilot; no GRS subject or detector data.
 vox=[]
 for j in range(23):
  t=int(a['robot'+str(j)+'_time'][0]); m=m_pose(a,md,t)
  x=transform(a['robot'+str(j)],m); xx0=x[(x[:,2]>.12)&(x[:,2]<1.83)]
  vox.extend(np.unique(np.floor(xx0/.12).astype(np.int32),axis=0))
 ps,n=np.unique(np.array(vox),axis=0,return_counts=True)
 bg=cKDTree((ps[n>=8]+.5)*.12)
 here=os.getcwd();cache=navbuf(indir)
 seen=set();attempt=[];miss=0; seed_t0=hist[-1][0]
 for log,b in payloads(cache,'/robot/rslidar_points'):
  t,frame=cdr(b)
  if t<=seed_t0 or t in seen:continue
  seen.add(t);m=m_pose(a,md,t)
  if m is None:continue
  xx0,_=xyz(b);xx0=xx0[np.isfinite(xx0).all(axis=1)]
  scans=transform(xx0,m)
  tail=hist[-6:];tv=(np.array([tm for tm,p in tail])-tail[-1][0])/1e9
  pts=np.array([p for tm,p in tail])
  v=np.linalg.lstsq(np.c_[tv,np.ones(len(tv))],pts,rcond=None)[0][0]
  if np.linalg.norm(v)>2:v*=2/np.linalg.norm(v)
  dt=(t-hist[-1][0])/1e9
  pred=hist[-1][1]+v*dt
  cs=candidates(scans,pred,bg)
  plausible=[q for q in cs if q['dist']<(.40+min(dt,.5)*.55)]
  # No strong competing position within 0.12 cost unless the proposed
  # centroids are within one body-radius of each other.
  if len(plausible)>1 and plausible[1]['cost']-plausible[0]['cost']<.12 and np.linalg.norm(plausible[0]['xy']-plausible[1]['xy'])>.28:
   status='ambiguous';miss+=1
  elif plausible:
   status='observed';p=plausible[0]['xy'];hist.append((t,p));miss=0
  else:
   status='missing';miss+=1
  attempt.append(dict(t_native_ns=t,elapsed_log_s=(log-cache[-1])/1e9,status=status,near_candidates=len(plausible),n=plausible[0]['n'] if status=='observed' else 0))
  if miss>=5: break
 os.chdir(here)
 out=dict(seed_count=len(ts),seed_xy=xx,seed_t_ns=ts,static_voxels=int(len(bg.data)),attempts=attempt,
     locked_observations=[(int(t),z.tolist()) for t,z in hist],scope='no independent person label read')
 p=pathlib.Path(output);p.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
 obs=[x for x in attempt if x['status']=='observed']
 print('source lock SHA256',hashlib.sha256(p.read_bytes()).hexdigest(), 'observed',len(obs),'attempts',len(attempt), 'last', obs[-1] if obs else None,'end',attempt[-1] if attempt else None)
if __name__=='__main__':run(*sys.argv[1:])
