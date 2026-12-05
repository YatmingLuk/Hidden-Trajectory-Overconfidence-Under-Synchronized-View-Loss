"""After candidate anchors are locked, open only the hidden subject reference."""
from preflight import *
def score(path,expected,max_bracket_ms=30):
 raw=Path(path).read_bytes()
 assert hashlib.sha256(raw).hexdigest()==expected
 a=json.loads(raw)
 who={'1':'yellow','0':'green' if a['bag_name']=='dynamic' else 'orange'}[a['selected_class']]
 chosen=a['anchors'][a['selected_class']]['anchors']
 assert len(chosen)==4 and all(chosen)
 con,stream,mid,_,_,_=sess(a['target_elapsed_s'],a['bag_name'],[(-.3,.3)] if a['bag_name']!='static' else None)
 assert mid==a['center_nominal_ns']
 need=f'/vicon/helmet_{who}/helmet_{who}' if a['bag_name']=='dynamic' else f'/vicon/{who}_helmet/{who}_helmet'
 # b-med(ingest−header) maps nominal host time to the Vicon header epoch.
 target=mid-a['vicon_median_receive_minus_header_ns']
 rows=[]
 for h,d in records(stream):
  if h[b'op']!=b'\x05':continue
  assert h[b'compression']==b'none'
  for q,v in records(io.BytesIO(d)):
   if q[b'op']!=b'\x02' or con[u32(q[b'conn'])][0]!=need:continue
   t=ros_time(v,4)-target
   if abs(t)>200_000_000:continue
   l=16+u32(v,12); l+=4+u32(v,l)
   p=struct.unpack_from('<3d',v,l)
   if not any(p):continue
   rows.append((t,p))
 t,v=zip(*sorted(rows)) if rows else ((),());t=np.asarray(t,dtype=np.int64)
 assert len(t)==len(np.unique(t))
 targets={}; support={}
 dt=(-100,-50,0,50,100)
 for tm in dt:
  tt=tm*1e6
  i=np.searchsorted(t,tt)
  if i<len(t) and t[i]==tt:
   support[str(tm)]={"valid":True,"span_ms":0.0}
   targets[str(tm)]=np.array(v)[i,:2]
   continue
  gap=float((t[i]-t[i-1])/1e6) if 0<i<len(t) else None
  support[str(tm)]={"valid":gap is not None and gap<=max_bracket_ms,"span_ms":gap,"nearest_nonzero_ms":float(min(abs(t-tt))/1e6) if len(t) else None}
  if not support[str(tm)]["valid"]:continue
  targets[str(tm)]=np.array([np.interp(tt,t,np.array(v)[:,j]) for j in [0,1]])
 def estimate(i,j):
  x,y=chosen[i],chosen[j];ta,tb=x['t_s'],y['t_s']
  assert ta<0<tb
  return (tb*np.array(x['position'][:2])-ta*np.array(y['position'][:2]))/(tb-ta)
 metrics={}
 for label,i,j in [('outer_only',0,3),('near_before',1,3),('near_after',0,2),('near_both',1,2)]:
  p=estimate(i,j)
  metrics[label]={str(k):float(np.linalg.norm(p-targets[str(k)])) if str(k) in targets else None for k in dt}
 return dict(source_lock_sha256=expected,scope='one indoor mechanism window, horizontal helmet proxy, point scores',
              reference_offsets_ms=list(dt),nonzero_subject_reference_in_400ms=len(t),
              max_reference_bracket_ms=max_bracket_ms,reference_brackets=support,scores_m_by_arm=metrics,nominal_both_minus_outer_m=metrics['near_both']['0']-metrics['outer_only']['0'] if '0' in targets else None)
if __name__=='__main__':
 args=sys.argv[1:]; limit=float(args[2]) if len(args)>2 else 30; s=score(*args[:2],max_bracket_ms=limit);Path(f'{json.loads(Path(args[0]).read_text())["bag_name"]}_score_{limit:g}ms.json').write_text(json.dumps(s,sort_keys=True,indent=2)+'\n')
 print(s)
