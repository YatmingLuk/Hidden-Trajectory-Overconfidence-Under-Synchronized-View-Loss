"""Post-score S8 mechanism audit on two immutable REveL input locks."""
import json,hashlib,sys,struct
from pathlib import Path
import numpy as np
from preflight import sess
from inventory import records,ros_time,u32
from io import BytesIO

LOCKS={
 "static":"340a48ea14328bde850c585610cfd6f1c86e1fa97fcb4c0a23e4675247e01ddb",
 "dog_like":"b65e2e8a402630f5253359c12e4d0e75645f79536b5ff7201f1bcf5a98e7031d",
}
ARMS={"outer_only":(0,3),"near_before":(1,3),"near_after":(0,2),"near_both":(1,2)}
def vicon_ref(a):
 # Use identical original cached data ranges rather than caching new overlapping downloads.
 windows=None if a["bag_name"]=="static" else [(-13,-11),(-5,-3),(3,5),(11,13),(-.3,.3)]
 con,stream,mid,*_=sess(a["target_elapsed_s"],a["bag_name"],windows)
 assert mid==a["center_nominal_ns"]
 who={"1":"yellow","0":"orange"}[a["selected_class"]]
 target=mid-a["vicon_median_receive_minus_header_ns"]
 rows={}; native_stamps=set()
 for h,d in records(stream):
  if h[b"op"]!=b"\x05":continue
  assert h[b"compression"]==b"none"
  for q,v in records(BytesIO(d)):
   if q[b'op']!=b'\x02' or con[u32(q[b'conn'])][0]!=f'/vicon/{who}_helmet/{who}_helmet':continue
   t=ros_time(v,4)-target
   native_stamps.add(t)
   l=16+u32(v,12);l+=4+u32(v,l)
   x=struct.unpack_from("<3d",v,l)
   if not any(x):continue
   if t in rows: assert rows[t]==x
   rows[t]=x
 t=np.array(sorted(rows),dtype=np.int64)
 return t,np.array([rows[k] for k in t])[:,:2],np.array(sorted(native_stamps),dtype=np.int64)
def query(t,xy,t0,maxgap):
 q=int(np.rint(t0*1e9));i=np.searchsorted(t,q)
 if i<len(t) and t[i]==q:return xy[i],0.
 if i==0 or i==len(t):return None,None
 dt=(t[i]-t[i-1])/1e6
 if dt>maxgap:return None,float(dt)
 return xy[i-1]+(xy[i]-xy[i-1])*((q-t[i-1])/(t[i]-t[i-1])),float(dt)
def estim(t,p,ij):
 i,j=ij
 assert t[i]<0<t[j]
 return (t[j]*p[i]-t[i]*p[j])/(t[j]-t[i])
def calc(t,l,r,y):
 e=l-r
 out={}
 for k,ij in ARMS.items():
  if not np.isfinite(r[list(ij)]).all():continue
  g=estim(t,r,ij)-y
  d=estim(t,e,ij)
  zn=estim(t,l,ij)-y
  assert np.allclose(g+d,zn,atol=1e-12,rtol=0)
  gross=float(zn@zn); gg=float(g@g);dd=float(d@d);inter=float(2*g@d)
  assert abs(gross-gg-dd-inter)<1e-10
  # Single anchor substitutions: near fix only gets true coordinate, same far fix;
  # all-far-corrected uses measured near point (if present).
  def sub(ids):
   l0=l.copy();l0[list(ids)]=r[list(ids)];return float(np.linalg.norm(estim(t,l0,ij)-y))
  near=[i for i in ij if i in (1,2)];far=[i for i in ij if i in (0,3)]
  tt,pp=-t[::-1],l[::-1]; rev=estim(tt,pp,(3-ij[1],3-ij[0]))
  assert np.allclose(rev,estim(t,l,ij),atol=1e-12,rtol=0)
  out[k]=dict(observed_error_m=float(np.linalg.norm(zn)),geometry_only_error_m=float(np.linalg.norm(g)),
   near_corrected_only_error_m=sub(near),far_corrected_only_error_m=sub(far),
   observed_sq_m2=gross,geometry_sq_m2=gg,projected_anchor_error_sq_m2=dd,interaction_m2=inter)
 def compare(before,after):
  keys=('observed_error_m','geometry_only_error_m','near_corrected_only_error_m',
      'far_corrected_only_error_m','observed_sq_m2','geometry_sq_m2','projected_anchor_error_sq_m2','interaction_m2')
  if before not in out or after not in out:return None
  v={k:out[after][k]-out[before][k] for k in keys}
  assert abs(v['observed_sq_m2']-v['geometry_sq_m2']-v['projected_anchor_error_sq_m2']-v['interaction_m2'])<1e-10
  return v
 def error(arm,p):
  return float(np.linalg.norm(estim(t,p,ARMS[arm])-y))
 def pair(ids):
  u=l.copy(); ix=[i for i in ids if np.isfinite(r[i]).all()]
  if list(ids)!=ix:return None
  u[ix]=r[ix]
  return dict(before_m=error('near_before',u),after_m=error('near_after',u),
              after_minus_before_m=error('near_after',u)-error('near_before',u))
 # Each single-near replacement holds every other position, including a
 # far point lacking a reference, at its measured value.
 return dict(anchor_proxy_discrepancies_m=[float(np.linalg.norm(v)) if np.isfinite(v).all() else None for v in e],
   arms=out,full_after_minus_before=compare('near_before','near_after'),
   shared_arm_comparisons={f'{b}_minus_{a}':compare(a,b) for a,b in [('outer_only','near_after'),('near_after','near_both')]},
   near_only_replacements={'unchanged':pair([]),'before_corrected':pair([1]),
    'after_corrected':pair([2]),'both_near_corrected':pair([1,2])})

def run(root,bag):
 p=root/f'{bag}_anchor_lock_private.json'; raw=p.read_bytes()
 assert hashlib.sha256(raw).hexdigest()==LOCKS[bag]
 a=json.loads(raw);cs=a['anchors'][a['selected_class']]['anchors']; ts=np.array([x['t_s'] for x in cs]);l=np.array([x['position'] for x in cs])[:,:2]
 t,r,native=vicon_ref(a)
 old=json.loads((root/f'{bag}_score_30ms.json').read_text())['scores_m_by_arm']
 runs=[]; base_reclaims=0
 for mid_ms in (-100,-50,0,50,100):
  y,qgap=query(t,r,mid_ms/1e3,30)
  for arm,ij in ARMS.items():
   error=None if y is None else float(np.linalg.norm(estim(ts,l,ij)-y))
   assert (error is None and old[arm][str(mid_ms)] is None) or (error is not None and abs(error-old[arm][str(mid_ms)])<1e-9)
   base_reclaims+=1
  # Sweep a common reference-clock offset, and isolate the original output
  # query stress (hold anchor query times nominal).
  for protocol in ['joint_clock','midpoint_only_clock']:
   s=mid_ms/1e3 if protocol=='joint_clock' else 0.
   vals=[query(t,r,v+s,30) for v in ts]
   row=dict(protocol=protocol,clock_shift_ms=mid_ms,midpoint_bracket_ms=qgap,
            anchor_brackets_ms=[g for _,g in vals])
   row['anchor_nearest_nonzero_ms']=[float(np.min(abs(t-(x+s)*1e9))/1e6) if len(t) else None for x in ts]
   row['reference_samples_in_anchor_neighborhood']=[int(np.sum(abs(t-(x+s)*1e9)<=.25*1e9)) for x in ts]
   row['all_vicon_messages_in_anchor_neighborhood']=[int(np.sum(abs(native-(x+s)*1e9)<=.25*1e9)) for x in ts]
   if y is not None:
    row.update(calc(ts,l,np.array([v if v is not None else [np.nan,np.nan] for v,_ in vals]),y))
   runs.append(row)
 return dict(input_lock_sha256=LOCKS[bag],holdout_midpoint_arm_cells_verified=base_reclaims,
   source_side=[dict(time_s=z["t_s"],points=z["n"],cloud_to_label_ms=z["cloud_to_label_ms"],
                     point_span_ms=z["point_offsets_ms"][2]-z["point_offsets_ms"][0]) for z in cs],runs=runs)
if __name__=='__main__':
 out={k:run(Path(sys.argv[1]),k) for k in LOCKS}
 Path(sys.argv[2]).write_text(json.dumps(out,sort_keys=True,indent=2,allow_nan=False)+'\n')
 for k,v in out.items():
  print(k)
  for d in v['runs']:
   if d['protocol']=='joint_clock':print(d.get('clock_shift_ms'),d.get('reference_samples_in_anchor_neighborhood'),d.get('anchor_proxy_discrepancies_m'),{k:round(v['after_minus_before_m'],3) if v else None for k,v in d.get('near_only_replacements',{}).items()})
