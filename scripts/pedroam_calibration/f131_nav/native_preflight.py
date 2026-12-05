"""Bounded native clock and persistent label-ID audit; no poses are exported."""
from mcap_ranges import *
from concurrent.futures import ThreadPoolExecutor
import numpy as np
def varint(b,i):
 x=0
 for j in range(10):
  c=b[i];i+=1;x|=(c&127)<<(7*j)
  if c<128:return x,i
 raise ValueError('long varint')
def proto(b):
 i=0
 while i<len(b):
  f,i=varint(b,i);k=f&7
  if k==0:v,i=varint(b,i)
  elif k in (1,5):n={1:8,5:4}[k];v=b[i:i+n];i+=n
  elif k==2:n,i=varint(b,i);v=b[i:i+n];i+=n
  else:raise ValueError(k)
  yield f>>3,v
def dec(z,c):
 rr=list(records(z));assert len(rr)==1 and rr[0][0]==6
 f=io.BytesIO(rr[0][1]);first,last,size,crc=read(f,'QQQI');codec=string(f)
 x=f.read(read(f,'Q'));raw=zstd.ZstdDecompressor().decompress(x,max_output_size=size)
 assert len(raw)==size and len(x)==c['compressed']
 if crc:assert zlib.crc32(raw)==crc
 return raw
def cdr(payload):
 assert payload[:2]==b'\x00\x01'
 tt,ns,n=struct.unpack_from('<iII',payload,4); assert ns<10**9 and n>0
 return tt*10**9+ns,payload[16:16+n-1].decode()
def stat(v):return [round(float(x),6) for x in np.percentile(v,[0,5,50,95,100])] if len(v) else []
def run(k,lo_s=5,span=24):
 s=scan(k);con,c,sc,st,summ=s.summary()
 lo=st['first']+lo_s*10**9;hi=lo+span*10**9
 pick=[x for x in c if x['start_ns']<hi and x['end_ns']>=lo]
 assert pick and all(x['codec']=='zstd' for x in pick)
 start=pick[0]['byte_start'];end=pick[-1]['byte_start']+pick[-1]['chunk_bytes']
 cuts=[start]+list(range(start+16000000,end,16000000))+[end]
 pairs=list(zip(cuts,cuts[1:])); print('range',start,end,len(pick),flush=True)
 chunks_digest=hashlib.sha256()
 with ThreadPoolExecutor(8) as ex:
  all_bytes=b''.join(ex.map(lambda ab:s.get(*ab),pairs))
 chunks_digest.update(all_bytes)
 ids=collections.defaultdict(list); counts=collections.Counter();header_times=collections.defaultdict(list)
 receipt=collections.defaultdict(list); frames=collections.defaultdict(set);refs=[];inside=collections.defaultdict(list); lidar_data=collections.defaultdict(set); lidar_counts=collections.Counter()
 for v in pick:
  idx=v['byte_start']-start
  for op,d in records(dec(all_bytes[idx:idx+v['chunk_bytes']],v)):
   if op!=5:continue
   chan,seq,log,pub=struct.unpack_from('<HIQQ',d); payload=d[22:]
   if not lo<=log<hi:continue
   topic=con[chan]['topic'];counts[topic]+=1
   if topic in ('/robot/camera/color/image_raw','/robot/rslidar_points','/grs/rslidar_points','/grs/camera/color/image_raw','/robot/amcl_pose'):
    native,frame=cdr(payload);header_times[topic].append(native);receipt[topic].append(log);frames[topic].add(frame)
   if topic=='/robot/rslidar_points':
    lidar_data[native].add(hashlib.sha256(payload).digest());lidar_counts[native]+=1
   if topic=='/annotations/pedestrians':
    refs.append(log);unique=set()
    for tag,ent in proto(payload):
     if tag!=2:continue
     fields=dict((j,x) for j,x in proto(ent) if j in (1,2,3))
     ident=fields[3]
     stamp=dict(proto(fields[1]));native=stamp[1]*10**9+stamp.get(2,0)
     assert ident not in unique
     unique.add(ident); ids[ident].append(log)
     assert fields[2] in (b'grs_rslidar',b'grs_map')
     inside['annotation_entity_log_minus_stamp_ms'].append((log-native)/1e6)
     frames[topic].add(fields[2].decode())
   if topic=='/telemetry/positions':
    k=sum(key.endswith('_x') and key.startswith('participant') for key in json.loads(payload))
    inside['telemetry_track_counts'].append(k)
 obst={}
 for k,ts in header_times.items():
  ts=np.array(ts,dtype=np.int64);log=np.array(receipt[k],dtype=np.int64)
  lag=log-ts
  obst[k]=dict(frame_ids=sorted(frames[k]),message_count=len(ts),log_minus_native_ms=stat(lag/1e6),native_interarrival_ms=stat(np.diff(ts)/1e6),offset_drift_ms=float((lag[-1]-lag[0])/1e6))
 def nearest(a,b):
  a,b=np.sort(a),np.sort(b)
  i=np.clip(np.searchsorted(b,a),1,len(b)-1)
  return stat(np.minimum(abs(a-b[i-1]),abs(a-b[i]))/1e6)
 rr=sorted(refs);support=[]
 for v in sorted(ids.values(),key=lambda q:(-len(q),q[0])):
  t=np.asarray(v,dtype=np.int64)
  support.append(dict(annotation_rows=len(t),first_s=float((t[0]-lo)/1e9),last_s=float((t[-1]-lo)/1e9),
   max_internal_gap_ms=float(np.diff(t).max()/1e6) if len(t)>1 else None,all_reference_ticks=(list(t)==rr)))
 a='/robot/camera/color/image_raw';b='/robot/rslidar_points';g='/grs/rslidar_points'
 return dict(scene=s.scene,revision=s.revision,source_bytes=s.size,range_bytes=len(all_bytes),range_start=start,range_end_exclusive=end,range_sha256=chunks_digest.hexdigest(),
  mcap_summary_sha256=summ,full_duration_s=(st['last']-st['first'])/1e9,full_message_count=st['messages'],
  window_start_s=lo_s,window_duration_s=span,decompressed_chunks=len(pick),topic_counts=counts,topics=obst,
  annotation_entity_log_minus_stamp_ms=stat(inside['annotation_entity_log_minus_stamp_ms']),annotation_frame_ids=sorted(frames['/annotations/pedestrians']),
  annotation_identity_support=support,
  onboard_lidar_unique_native_timestamps=len(lidar_data),
  onboard_lidar_distinct_payloads_per_native_stamp=dict(collections.Counter(len(z) for z in lidar_data.values())),
  onboard_lidar_message_multiplicity_per_native_stamp=dict(collections.Counter(lidar_counts.values())),telemetry_participant_counts=stat(inside['telemetry_track_counts']),
  nearest_log_camera_to_onboard_lidar_ms=nearest(receipt[a],receipt[b]),
  nearest_native_camera_to_onboard_lidar_ms=nearest(header_times[a],header_times[b]),
  nearest_log_annotation_to_grs_lidar_ms=nearest(refs,receipt[g]),
  scope='timestamp/topic and persistent external ID preflight only; no onboard identity visibility test, pose transform validation or scoring')
if __name__=='__main__':
 out=run(int(sys.argv[1]));pathlib.Path(sys.argv[2]).write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');print(out)
