"""Release external ID/positions after a hash-locked onboard track; report only scalar diagnostics."""
from track import *
from scipy.spatial.transform import Rotation as R
LOCK='406599fa68ee4f78154d004ed7b4a65054573f5bad0b52281f2c035c5218bf12'
def load_ref(cache):
 poses=collections.defaultdict(list)
 for log,b in payloads(cache,'/annotations/pedestrians'):
  for field,u in proto(b):
   if field!=2:continue
   d=dict(proto(u))
   assert d[2]==b'grs_rslidar' and 8 in d
   stamp=dict(proto(d[1]));t=stamp[1]*10**9+stamp.get(2,0);assert t==log
   cube=dict(proto(d[8]));pose=dict(proto(cube[1]));pos=dict(proto(pose[1]))
   p=[struct.unpack('<d',pos[k])[0] if k in pos else 0. for k in (1,2,3)]
   poses[d[3]].append((t,p))
 return {k:(np.array([t for t,x in z],dtype=np.int64),np.array([x for t,x in z])) for k,z in sorted(poses.items())}
def query(ts,x,t):
 i=np.searchsorted(ts,t)
 if i<len(ts) and ts[i]==t:return x[i]
 if i==0 or i==len(ts) or ts[i]-ts[i-1]>.125e9:return np.full(3,np.nan)
 return x[i-1]+((t-ts[i-1])/(ts[i]-ts[i-1]))*(x[i]-x[i-1])
def run(indir,align,static_tf,obs,seed,output):
 o=pathlib.Path(obs).read_bytes();assert hashlib.sha256(o).hexdigest()==LOCK
 a=json.loads(o); pose=json.loads(pathlib.Path(static_tf).read_text())['/connector/tf_static'][0]
 refine=json.loads(pathlib.Path(align).read_text())['structure']['15']['fit_dx_dy_dz_m_yaw_deg']
 p0=R.from_euler('xyz',pose['rpy_degrees'],degrees=True)
 rm=R.from_euler('z',refine[-1],degrees=True)
 t0=np.asarray(pose['translation_m']);d=np.asarray(refine[:3])
 lock={int(t):np.array(p) for t,p in a['locked_observations']}
 short=json.loads(pathlib.Path(seed).read_text())['scan']
 seed_logs={i['native_ns']:i['relative_log_s'] for i in short.values()}
 attempts=a['attempts']; of=[(x['t_native_ns'],x['elapsed_log_s']) for x in attempts if x['status']=='observed']
 times=a['seed_t_ns']; seed_t=[seed_logs[x] for x in times]; n=len(seed_t)
 here=os.getcwd()
 cb=navbuf(indir);first=cb[-1];refs=load_ref(cb);os.chdir(here)
 ids=list(refs)
 assert len(ids)==5
 vals=[]
 alls=seed_t+[t for _,t in of]
 XY=np.array([lock[x] for x in times]+[lock[x] for x,_ in of])
 robot=np.c_[XY,np.zeros(len(XY))]
 rb=p0.apply(robot)+t0
 # Compare two static-only transforms; choose identity on seed prefix only.
 for branch in ['level_connector','level_plus_static_fit']:
  x=rb if branch=='level_connector' else rm.apply(rb)+d
  for shift in (-100,-50,0,50,100):
   q=[first+round(t*1e9)+shift*10**6 for t in alls]
   others=np.array([R.from_euler('y',15,degrees=True).apply(np.array([query(*refs[k],t) for t in q]))[:,:2] for k in ids])
   D=np.linalg.norm(others-x[None,:,:2],axis=-1)
   pref=np.nanmedian(D[:,:n],axis=1)
   order=np.argsort(pref);j=order[0]
   near=float(pref[j]);margin=float(pref[order[1]]-pref[j])
   complete=np.isfinite(D[j,:n]).sum()
   bind=near<=.8 and margin>=.3 and complete>=8
   alias=hashlib.sha256(ids[j]).hexdigest()[:10] if bind else None
   r=dict(branch=branch,reference_shift_ms=shift,seed_support=int(complete),seed_median_distance_m=near,
          seed_second_minus_first_m=margin,seed_bound=bool(bind),reference_alias=alias)
   if bind:
    index=np.arange(n,len(alls));ds=D[:,n:];sub=np.delete(ds,j,axis=0)
    informative=np.isfinite(ds).all(axis=0)
    target=ds[j];sep=np.min(sub,axis=0)-target
    rows=[]
    for start,end in [(7.45,10),(10,15),(15,20),(20,22),(22,24.5)]:
     inside=(np.array(alls[n:])>=start)&(np.array(alls[n:])<end)&informative
     rows.append(dict(start_s=start,end_s=end,valid_observed=int(inside.sum()),nearest_same_id=int((inside&(sep>0)).sum()),
      separated_margin_030m=int((inside&(sep>.30)).sum()),median_reference_discrepancy_m=float(np.median(target[inside])) if inside.any() else None))
    r.update(all_supported=int(informative.sum()),same_id_nearest_all=int((informative&(sep>0)).sum()),
             same_id_separated_all=int((informative&(sep>.30)).sum()),ranges=rows)
   vals.append(r)
 q=pathlib.Path(output)
 q.write_text(json.dumps(dict(source_track_sha256=LOCK,seed_count=n,postseed_observed=len(of),
  attempts_by_status=dict(collections.Counter(x['status'] for x in attempts)),branches=vals,scope='association diagnostic only, not a hidden-midpoint prediction score'),indent=2,sort_keys=True,allow_nan=False)+'\n')
 for v in vals:
  print(v)
if __name__=='__main__':run(*sys.argv[1:])
