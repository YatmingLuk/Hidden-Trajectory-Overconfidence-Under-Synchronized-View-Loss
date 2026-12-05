"""REveL clock check using only the rig and sensor headers, no participant poses."""
from inventory import *
import bz2,hashlib,numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.transform import Rotation as R
from collections import defaultdict

def analyse_block(name,con,ch,idx,f,span=6):
 lo=min(v[1] for v in ch);hi=max(v[2] for v in ch)
 mid=lo+int((hi-lo)*f)
 ix=[i for i,q in enumerate(ch) if q[2]>=mid-span*5e8 and q[1]<mid+span*5e8]
 ii=max(ix)
 a,b=ch[min(ix)][0],ch[ii+1][0] if ii+1<len(ch) else idx
 # Bounded downloads, skip only operation payloads not needed for the clock audit.
 cuts=[a]+list(range(a+12_000_000,b,12_000_000))+[b]
 offsets=defaultdict(list); metadata={}
 with cf.ThreadPoolExecutor(6) as workers:
  raw=b"".join(workers.map(lambda ab:get(name,*ab),zip(cuts,cuts[1:])))
 fobj=io.BytesIO(raw);seen=0
 for h,d in records(fobj):
  if h[b'op']!=b'\x05':continue
  seen+=1
  if h[b'compression']==b'bz2': d=bz2.decompress(d)
  else: assert h[b'compression']==b'none'
  assert len(d)==u32(h[b'size'])
  for q,p in records(io.BytesIO(d)):
   if q[b'op']!=b'\x02':continue
   topic,kind=con[u32(q[b'conn'])]
   if topic not in ("/dvs/imu","/dvs/image_raw","/bf_lidar/imu","/bf_lidar/points_raw","/vicon/event_lidar/event_lidar"):continue
   bag=ros_time(q[b'time']);stamp=ros_time(p,4)
   if not stamp:continue
   pos=16+u32(p,12)
   vals=[]
   if kind=='sensor_msgs/Imu':
    v=struct.unpack_from("<37d",p,pos)
    vals=[*v[13:16],*v[25:28],v[16]]
   if kind=='geometry_msgs/TransformStamped':
    pos+=4+u32(p,pos)
    vals=list(struct.unpack_from("<7d",p,pos))
   offsets[topic].append([bag,stamp,vals])
 assert seen==len(ix)
 return offsets,dict(frac=f,bytes=len(raw),nchunks=seen,sha256=hashlib.sha256(raw).hexdigest(),first_byte=a,last_byte_exclusive=b)
def quant(v):return [float(x) for x in np.percentile(v,[0,5,50,95,100])]
def proc(d):
 out={}
 for k,rows in d.items():
  bg,s,v=map(list,zip(*rows));b=np.array(bg,dtype=np.int64);s=np.array(s,dtype=np.int64);v=np.array(v)
  out[k]=dict(n=len(s),bag_minus_header_ms=quant((b-s)/1e6),median_native_interval_ms=float(np.median(np.diff(np.unique(s)))/1e6))
  if k.endswith('/imu'):
   out[k]['angular_norm']=quant(np.linalg.norm(v[:,:3],axis=1));out[k]['accel_norm']=quant(np.linalg.norm(v[:,3:6],axis=1))
   out[k]['angular_covariance_00']=quant(v[:,6])
  if k.startswith('/vicon/'):
   out[k]['rig_pos_p95_radius_m']=float(np.quantile(np.linalg.norm(v[:,:3]-np.median(v[:,:3],axis=0),axis=1),.95))
 return out
def align(d):
 # Normalize by each domain's observed median receive offset just for searching;
 # movement signals choose the relative correction. No participant topics loaded.
 common=min(row[0][0] for row in d.values())
 def series(topic):
  b,s,v=zip(*d[topic]); t=(np.array(s,dtype=np.int64)-common+int(np.median(np.array(b,dtype=np.int64)-s)))/1e9
  ix=np.argsort(t);return t[ix],np.array(v)[ix]
 if not d.get("/vicon/event_lidar/event_lidar"):return {"rig_vicon_support":"absent in block"}
 tv,x=series('/vicon/event_lidar/event_lidar')
 good=np.isfinite(x).all(axis=1)&(np.linalg.norm(x[:,3:],axis=1)>.1)&(np.linalg.norm(x[:,:3],axis=1)>1e-9)
 tv,x=tv[good],x[good]
 vel=(R.from_quat(x[:-1,3:]).inv()*R.from_quat(x[1:,3:])).magnitude()
 dt=np.diff(tv); ok=(dt>.001)&(dt<.04)
 sa=(tv[:-1][ok]+tv[1:][ok])/2;sv=vel[ok]/dt[ok]
 def best(t0,y0,t1,y1):
  t=np.arange(max(t0[0],t1[0])+0.55,min(t0[-1],t1[-1])-0.55,.005)
  if len(t)<150: return {}
  a=gaussian_filter1d(np.interp(t,t0,y0),6)
  std=float(a.std())
  if std<1e-8:return dict(x_std=std)
  deltas=np.arange(-100,101)*.005
  cr=np.array([np.corrcoef(a,gaussian_filter1d(np.interp(t+delta,t1,y1),6))[0,1] for delta in deltas])
  if not np.isfinite(cr).any():return dict(x_std=std)
  j=int(np.nanargmax(cr))
  good=np.isfinite(cr)&(cr>=cr[j]-.03)
  return dict(argmax_shift_ms=float(deltas[j]*1000),pearson=float(cr[j]),x_std=std,y_std=float(np.std(np.interp(t+deltas[j],t1,y1))),within_0p03_ms=[float(z*1000) for z in (deltas[good][0],deltas[good][-1])])
 out={}
 for k in ('/dvs/imu','/bf_lidar/imu'):
  t,v=series(k); out[k+"_gyro_vs_vicon"]=best(sa,sv,t,np.linalg.norm(v[:,:3],axis=1))
 t0,v0=series('/dvs/imu');t1,v1=series('/bf_lidar/imu')
 out['dvs_vs_lidar_accel_norm']=best(t0,np.linalg.norm(v0[:,3:6],axis=1),t1,np.linalg.norm(v1[:,3:6],axis=1))
 return out

def run(name, fractions):
 con,ch,p=index(name)
 results=[]
 for f in fractions:
  d,summary=analyse_block(name,con,ch,p,f)
  row=dict(**summary,topics=proc(d),alignment=align(d))
  print(name,f,json.dumps(row['alignment']),flush=True)
  results.append(row)
 return results
if __name__=='__main__':
 name=sys.argv[1]
 out=run(name,[float(f) for f in sys.argv[2:]])
 Path(name+"-clock.json").write_text(json.dumps(out,sort_keys=True,indent=2)+"\n")
