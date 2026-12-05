"""Compare stationary-surface alignment using no reference person coordinates."""
from pathlib import Path
import json,sys,hashlib
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as R,Slerp

def fit_mat(t,v,tt):
 ix=np.searchsorted(t,tt)
 if ix<=0 or ix>=len(t):return None
 assert t[ix-1]<=tt<=t[ix]
 f=float((tt-t[ix-1])/(t[ix]-t[ix-1]))
 T=np.eye(4); T[:3,3]=(1-f)*v[ix-1,:3]+f*v[ix,:3]
 T[:3,:3]=Slerp([0,1],R.from_quat(v[ix-1:ix+1,3:]))([f]).as_matrix()[0]
 return T, float((t[ix]-t[ix-1])/1e6),float(min(tt-t[ix-1],t[ix]-tt)/1e6)
def transform(x,m):return x@m[:3,:3].T+m[:3,3]
def rot(x,v):return R.from_euler('y',v,degrees=True).apply(x)
def occupancy(x0,angle):
 scale=.2
 vox=[]
 for x in x0:
  y=rot(x,angle)
  k=np.unique(np.floor(y/scale).astype(int),axis=0)
  vox.extend(k)
 v,c=np.unique(np.array(vox),axis=0,return_counts=True)
 # Only locations occupied in at least roughly 2/3 of stationary-rail scans.
 x=(v[c>=int(np.ceil(.66*len(x0)))]+.5)*scale
 return x
def ntransform(x,p):
 dx,dy,dz,ry=p
 return R.from_euler('z',ry,degrees=True).apply(x)+[dx,dy,dz]
def pool_dist(tree,pts,p):
 return tree.query(ntransform(pts,p),workers=1)[0]
def measure(tree,frames,p):
 ds=[pool_dist(tree,x,p) for x in frames]
 return dict(pooled_median_m=float(np.median(np.concatenate(ds))),
   pooled_p90_m=float(np.quantile(np.concatenate(ds),.90)),
   fraction_within_030m=float(np.mean(np.concatenate(ds)<.3)),
   frame_median_range_m=[float(v) for v in np.percentile([np.median(d) for d in ds],[0,50,100])],
   n_frames=len(ds),per_frame_median_m=[float(np.median(d)) for d in ds],n_points=int(sum(map(len,ds))))
def run(in_path,tfpath):
 a=np.load(in_path);raw=Path(tfpath).read_bytes()
 tf=json.loads(raw)['/connector/tf_static'][0]
 con=np.eye(4);con[:3,:3]=R.from_euler('xyz',tf['rpy_degrees'],degrees=True).as_matrix();con[:3,3]=tf['translation_m']
 md={tuple(v):k for k,v in json.loads(str(a['metadata'])).items()}
 chains=[('map','odom'),('odom','base_link'),('base_link','robot_rslidar')]
 query_sides={};r0=[]
 starts=np.arange(6,29)
 for j in range(len(starts)):
  native,log=a[f'robot{j}_time']
  mr=np.eye(4)
  for p in chains:
   k=md[p];u=fit_mat(a[k+'_ns'],a[k],native)
   assert u is not None
   m,b,n=u;mr=mr@m
   side=query_sides.setdefault(' -> '.join(p),{'native_brackets_ms':[],'native_nearest_ms':[],'mcap_time_inside_native_support':0,'mcap_time_nearest_ms':[]})
   side['native_brackets_ms'].append(b);side['native_nearest_ms'].append(n)
   v=a[k+'_ns']
   side['mcap_time_nearest_ms'].append(float(np.min(abs(v-log))/1e6))
   side['mcap_time_inside_native_support']+=int(v[0]<=log<=v[-1])
  x=transform(a[f'robot{j}'],con@mr)
  # Cut both predicted floor and body-height bands from the registration fit.
  # Source transformed floor is near z=-2 in this published connector.
  x=x[(x[:,2]>-.10)&(x[:,2]<2.0)]
  r0.append(x[::max(1,int(np.ceil(len(x)/850)))])
 seq_grs=[a[f'grs{i}'] for i in range(len(starts))]
 obs={}
 for angle in (0,15,-15):
  g_train=occupancy(seq_grs[0::2],angle)
  g_eval=occupancy(seq_grs[1::2],angle)
  # Use stable upright structure above the person-height band only.
  g_train=g_train[(g_train[:,2]>-.10)&(g_train[:,2]<2.0)]
  g_eval=g_eval[(g_eval[:,2]>-.10)&(g_eval[:,2]<2.0)]
  tr=cKDTree(g_train);te=cKDTree(g_eval)
  pool=np.concatenate(r0[0::2])
  def loss(p):
   d=pool_dist(tr,pool,p)
   return float(np.mean(np.minimum(d,.65)**2))
  limits=[(-1.2,1.2),(-1.2,1.2),(-.45,.45),(-18,18)]
  fit=min((minimize(loss,start,bounds=limits,method='Powell',options=dict(maxiter=32,xtol=.002,ftol=1e-5)) for start in ([0,0,0,-8],[0,0,0,0],[0,0,0,8])),key=lambda r:r.fun)
  obs[str(angle)]=dict(g_train_occupied=len(g_train),g_eval_occupied=len(g_eval),
   authored_held=measure(te,r0[1::2],np.zeros(4)),fit_held=measure(te,r0[1::2],fit.x),
   authored_fit=measure(tr,r0[0::2],np.zeros(4)),corrected_fit=measure(tr,r0[0::2],fit.x),
   fit_dx_dy_dz_m_yaw_deg=list(fit.x),fit_robust_loss_m2=fit.fun)
 def q(y):return list(np.percentile(y,[0,50,95,100]))
 for v in query_sides.values():
  for k in ('native_brackets_ms','native_nearest_ms','mcap_time_nearest_ms'):v[k]=q(v[k])
 return dict(scene=46,sampled_elapsed_seconds=starts.tolist(),native_tf_time_support=query_sides,
    structure=obs,fit_slots=starts[0::2].tolist(),held_slots=starts[1::2].tolist(),connector_sha256=hashlib.sha256(raw).hexdigest(),
    scope='stationary surfaces only; no person data, associations, or score')
if __name__=='__main__':
 j=run(sys.argv[1],sys.argv[2]);Path(sys.argv[3]).write_text(json.dumps(j,indent=2,sort_keys=True)+'\n')
 for k,v in j['structure'].items():print(k,v['fit_dx_dy_dz_m_yaw_deg'],v['authored_held'],v['fit_held'],flush=True)
 print(j['native_tf_time_support'])
