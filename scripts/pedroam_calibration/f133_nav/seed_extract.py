"""Manual anonymous RGB association and distinct-scan stability, without reference labels."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation as R
from align import fit_mat,transform
# A single visibly continuous left-hand body, in 320x240 contact-sheet tiles.
# Fixed from raw RGB only, before opening the projected clusters.
BODY_X=[97,98,102,100,103,108,109,111,116,119,124,128]
def run(structure,meta,raw,support="weak"):
 a=np.load(structure);d=json.loads(Path(meta).read_text());v=np.load(raw)
 k=np.array(d['camera']['k']);d0=np.array(d['camera']['d'])
 md={tuple(v):k for k,v in json.loads(str(a['metadata'])).items()}
 def mat(pair,t):
  kk=md[pair];return fit_mat(a[kk+'_ns'],a[kk],t)[0]
 optics=np.eye(4);optics[:3,:3]=R.from_euler('xyz',[-90.,0.,-90.],degrees=True).as_matrix()
 out=[];positions=[];tt=[]
 for i,u in enumerate(BODY_X):
  raw_xyz=v[str(i)];t=d['scan'][str(i)]['native_ns']
  tm=t+round(d['scan'][str(i)]['camera_minus_lidar_ms']*1e6)
  def basemap(s):return mat(('map','odom'),s)@mat(('odom','base_link'),s)
  robot=basemap(t)@mat(('base_link','robot_rslidar'),t)
  optical=basemap(tm)@mat(('base_link','camera_link'),tm)@optics
  w=transform(raw_xyz,robot); x=transform(w,np.linalg.inv(optical))
  b=np.isfinite(x).all(axis=1)&(x[:,2]>.8)&(x[:,2]<12)
  x=x[b];w=w[b]; y=x[:,:2]/x[:,2:]; h=np.sum(y*y,axis=1)
  p,q=y.T
  delta=np.column_stack([2*d0[2]*p*q+d0[3]*(h+2*p*p),d0[2]*(h+2*q*q)+2*d0[3]*p*q])
  y=(y*(1+d0[0]*h+d0[1]*h*h+d0[4]*h*h*h)[:,None]+delta)
  pxy=(y*np.diag(k)[:2]+k[:2,2])/2
  y0,y1=73,127; hx=9+i//5
  b=(abs(pxy[:,0]-u)<=hx)&(pxy[:,1]>=y0)&(pxy[:,1]<=y1)
  xx=x[b];ww=w[b];perm=np.argsort(xx[:,2]);xx,ww=xx[perm],ww[perm]
  clusters=np.split(np.arange(len(xx)),np.flatnonzero(np.diff(xx[:,2])>.25)+1)
  cand=[z for z in clusters if len(z)>=(5 if support=="weak" else max(8,.30*len(xx)))]
  row=dict(frame=i,relative_log_s=d['scan'][str(i)]['relative_log_s'],camera_minus_lidar_ms=d['scan'][str(i)]['camera_minus_lidar_ms'],roi=[u-hx,y0,u+hx,y1],candidate_cloud_returns=len(xx),cluster_size=0)
  if cand:
   index=cand[0];loc=np.median(ww[index],axis=0)[:2];tt.append(t)
   positions.append(loc);row.update(cluster_size=len(index),median_optical_depth_m=float(np.median(xx[index,2])),
    horizontal_spread_m=float(np.median(np.linalg.norm(ww[index,:2]-loc,axis=1))))
  out.append(row)
 p=np.array(positions);t0=np.array(tt,dtype=np.int64)
 nm={}
 if len(p)>=3:
  rel=(t0-t0[0])/1e9;A=np.column_stack([np.ones(len(p)),rel])
  fit=np.linalg.lstsq(A,p,rcond=None)[0]
  e=np.linalg.norm(p-A@fit,axis=1)
  nm=dict(input_scan_count=len(t0),time_span_s=float(rel[-1]),median_sensor_only_linear_residual_m=float(np.median(e)),
          p95_sensor_only_linear_residual_m=float(np.quantile(e,.95)),observed_speed_mps=float(np.linalg.norm(fit[1])))
 return dict(seed_t_ns=t0.tolist(),seed_xy_m=p.tolist(),windows=out,summary=nm,scope='short input-only anonymous manually associated track; residual is repeatability, not error against person truth')
if __name__=='__main__':
 a=run(*sys.argv[1:4],support=sys.argv[5] if len(sys.argv)>5 else 'weak');Path(sys.argv[4]).write_text(json.dumps(a,indent=2,sort_keys=True)+'\n')
 print(a['summary']);print([(z['frame'],z['cluster_size'],z.get('median_optical_depth_m')) for z in a['windows']])
