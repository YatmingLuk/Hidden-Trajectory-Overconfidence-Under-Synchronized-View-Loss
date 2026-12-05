"""Audit native streams and equal-budget opportunity, not scored model inputs."""
import sys,sqlite3,struct,collections
from pathlib import Path
import numpy as np
from rosbags.typesys import Stores,get_typestore
from scipy.spatial.transform import Rotation as R
ty=get_typestore(Stores.ROS2_HUMBLE)
def ns(h):return h.stamp.sec*10**9+h.stamp.nanosec
def arr(x):return np.array([x.x,x.y,x.z])
def rot(x):return R.from_quat([x.x,x.y,x.z,x.w]).as_matrix()
def H(x):
 T=np.eye(4);T[:3,:3]=rot(x.rotation);T[:3,3]=arr(x.translation);return T
def act(T,pt):return T[:3,:3]@pt+T[:3,3]
def get(db,topic):
 i,t=db.execute('select id,type from topics where name=?',[topic]).fetchone()
 sql='select data from messages where topic_id=? order by timestamp'
 return [ty.deserialize_cdr(b,t) for (b,) in db.execute(sql,[i])]
def inspect(db):
 static={(x.header.frame_id,x.child_frame_id):H(x.transform) for m in get(db,'/tf_static') for x in m.transforms}
 gt=collections.defaultdict(list)
 for m in get(db,'/tf'):
  for x in m.transforms:
   if x.header.frame_id=='world':gt[x.child_frame_id].append((ns(x.header),H(x.transform)))
 # Discard stale messages outside independent reference coverage, not by visual score.
 ref=gt['person_1']; base=gt['chair']; t0=ref[0][0]; t1=ref[-1][0]
 medbase=np.median([x[1][:3,3] for x in base],axis=0)
 Tbase=min((x[1] for x in base),key=lambda x:np.linalg.norm(x[:3,3]-medbase))
 def local(name):
  if name=='chair':return np.eye(4)
  items=[(a,T) for (a,b),T in static.items() if b==name];assert len(items)==1
  a,T=items[0];return local(a)@T
 def track(n):
  # interpolate held-out marker for audit only, never for locating inputs of a model
  tt=np.array([x[0]-t0 for x in ref]);v=np.array([x[1][:3,3] for x in ref])
  return np.array([np.interp(n-t0,tt,x) for x in v.T])
 def depth(c):
  con=db.execute('select id,type from topics where name=?',[f'/camera_{c}/depth/image_rect_raw']).fetchone()
  mt=get(db,f'/camera_{c}/depth/camera_info')[0]
  cal=np.array(mt.p).reshape(3,4)[:,:3]
  trans=np.linalg.inv(Tbase@local(mt.header.frame_id))
  rows=[]
  for (raw,) in db.execute('select data from messages where topic_id=? order by timestamp',[con[0]]):
   h=struct.unpack_from('<iI',raw,4); t=h[0]*10**9+h[1]
   if not t0<=t<=t1:continue
   g=track(t); g[2]-=.4
   p=act(trans,g)
   uv=(cal@p)[:2]/p[2]
   if p[2]<=0 or not (9<=uv[0]<mt.width-10 and 9<=uv[1]<mt.height-10):
    rows.append((t,False,None));continue
   im=ty.deserialize_cdr(raw,con[1]); assert im.encoding=='16UC1' and im.is_bigendian==0
   z=np.frombuffer(im.data,dtype='<u2').reshape(im.height,im.step//2)
   x,y=map(round,uv); chip=z[y-5:y+6,x-5:x+6].ravel()/1000
   err=np.abs(chip-p[2]);near=np.count_nonzero((chip>0)&(err<.30))
   rows.append((t,near>=8,int(near)))
  return rows
 def lidar():
  rows=[]
  for s in get(db,'/scan'):
   t=ns(s.header)
   if not t0<=t<=t1:continue
   p=act(np.linalg.inv(Tbase@local(s.header.frame_id)),track(t))[:2]
   a=s.angle_min+np.arange(len(s.ranges))*s.angle_increment
   rr=np.asarray(s.ranges); good=np.isfinite(rr)&(rr>=s.range_min)&(rr<=s.range_max)
   xy=rr[good,None]*np.array([np.cos(a[good]),np.sin(a[good])]).T
   near=np.count_nonzero(np.linalg.norm(xy-p,axis=1)<.4)
   rows.append((t,near>=2,int(near)))
  return rows
 D=[depth(1),depth(2)];L=lidar()
 return t0,t1,D,L,ref,base
def plan(t0,t1,d,l):
 step=400_000_000; starts=range(t0+250_000_000,t1-3_400_000_000,step)
 n=0;counts=collections.Counter();first=None;side=collections.Counter()
 for start in starts:
  n+=1; centers=[start+i*step for i in range(9)]
  def count(raw):return np.array([[sum(a-step//2<=t<a+step//2 for t,k,_ in raw),sum(a-step//2<=t<a+step//2 and k for t,k,_ in raw)] for a in centers],dtype=int)
  a,b=count(d),count(l)
  if not np.all(a[:,1]>0) or not np.all(b[:,1]>0):continue
  counts['consistent_geometry_all_cells']+=1
  base=b[2:7,0]
  success=[s for s in (-1,1) if b[2+s:7+s,0].sum()==base.sum()]
  counts['any_signed_equal_counts']+=bool(success);counts['both_signed_equal_counts']+=len(success)==2
  for s in success:side[s]+=1
  if len(success)==2 and first is None:first={'start_offset_s':(start-t0)/1e9,'midpoint_offset_s':(centers[4]-t0)/1e9,'end_offset_s':(centers[-1]-t0)/1e9,'depth_counts':a[:,0].tolist(),'lidar_counts':b[:,0].tolist()}
 return {'n_overlapping_windows':n,'feasibility':dict(counts),'sides':dict(side),'first_two_signed_candidate':first}


def run(input_db):
 import hashlib
 with sqlite3.connect(input_db.resolve().as_uri()+"?mode=ro",uri=True) as db:
  t0,t1,d,scan,ref,base=inspect(db)
  s=np.sort(np.array([x[0] for x in scan],dtype=np.int64))
  a=np.array([x[0] for x in d[1]],dtype=np.int64)
  k=np.searchsorted(s,a)
  gap=np.minimum(abs(a-s[np.clip(k,0,len(s)-1)]),abs(a-s[np.clip(k-1,0,len(s)-1)]))/1e6
  spread=np.ptp(np.array([z[1][:3,3] for z in base]),axis=0)
  return {
   "record":"https://zenodo.org/records/20044662",
   "sample_md5":"4be1f3ad595e89ec43e077bf141aae6e",
   "sqlite_sha256":hashlib.file_digest(input_db.open("rb"),"sha256").hexdigest(),
   "hat_reference_sample_count":len(ref),"chair_mocap_sample_count":len(base),
   "reference_span_s":(t1-t0)/1e9,
   "platform_position_axis_span_m":spread.tolist(),
   "diagnostic_input_counts":{
    name:{"native_records_within_reference_span":len(stream),
          "pass_truth_conditioned_geometry_only":int(sum(x[1] for x in stream))}
    for name,stream in [("depth1",d[0]),("depth2",d[1]),("lidar",scan)]},
   "depth2_to_nearest_scan_header_separation_ms":{
    str(q):float(np.percentile(gap,q)) for q in (50,95,100)},
   "readiness":plan(t0,t1,d[1],scan),"scored_walks":0,
  }

if __name__=="__main__":
 import argparse,json
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument("bag",type=Path)
 parser.add_argument("output",type=Path)
 args=parser.parse_args()
 args.output.write_text(json.dumps(run(args.bag),indent=2,allow_nan=False)+"\n")
