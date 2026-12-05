"""Lock one window and extract RGB-associated LiDAR positions, without subject Vicon."""
from preflight import *
import ast
from scipy.spatial.transform import Slerp
def yaml_array(file,key,length):
 lines=Path(file).read_text().splitlines()
 idx=next(i for i,l in enumerate(lines) if l.startswith(key+':'))
 s=lines[idx].split(':',1)[1].strip()
 return np.array(ast.literal_eval(s) if s else [ast.literal_eval(l.strip()[2:]) for l in lines[idx+1:idx+1+length]])
def xyz_project(x,k,d):
 nd=x[:,:2]/x[:,2:]
 s=np.sum(nd*nd,axis=1)
 q=nd*(1+d[0]*s+d[1]*s*s)[:,None]
 return q*np.diag(k)[:2]+k[:2,2]
def decode(p):
 o=16+u32(p,12)
 h,w,n=struct.unpack_from('<III',p,o);o+=12
 assert h==1 and n==5
 expected=[('x',0,7),('y',4,7),('z',8,7),('intensity',12,6),('point_time_offset',16,6)]
 for item in expected:
  nn=u32(p,o);o+=4;name=p[o:o+nn].decode();o+=nn
  off,kind,num=struct.unpack_from('<IBI',p,o);o+=9
  assert (name,off,kind)==item and num==1
 big,ps,rs,ds=struct.unpack_from('<BIII',p,o)
 assert big==0 and ps==20 and rs==ds==w*20
 return np.frombuffer(p,dtype=[('xyz','<f4',(3,)),('i','<u4'),('ns','<u4')],count=w,offset=o+13)
def run(sidecars,center_s,bag_name,planned_identity):
 cloud,labels,rig,mid,beg,byte=select(sidecars,center_s,bag_name)
 ck=Path(sidecars)/'revel-calibration.yaml'
 k=yaml_array(ck,'K',3);d=yaml_array(ck,'distortion',1)
 tl=yaml_array(ck,'T_c_l',4);tc=yaml_array(ck,'T_v_c',4)
 assert np.allclose(tl[:3,:3].T@tl[:3,:3],np.eye(3),atol=1e-6)
 assert np.allclose(tc[:3,:3].T@tc[:3,:3],np.eye(3),atol=1e-6)
 clock=json.loads(Path(bag_name+'-clock.json').read_text())[1]['topics']
 if '/vicon/event_lidar/event_lidar' in clock:
  vicon_m=int(round(clock['/vicon/event_lidar/event_lidar']['bag_minus_header_ms'][2]*1e6))
 else:
  usable=[q for q in json.loads(Path(bag_name+'-clock.json').read_text()) if '/vicon/event_lidar/event_lidar' in q['topics']]
  vicon_m=int(round(np.median([q['topics']['/vicon/event_lidar/event_lidar']['bag_minus_header_ms'][2] for q in usable])*1e6))
 # Estimate static transform from the rig marker only (midpoint subject unopened).
 vr=np.array([v for _,v in rig])
 wr=R.from_quat(vr[:,3:]).mean().as_matrix()
 wt=np.median(vr[:,:3],axis=0)
 rt=np.array([t for t,_ in rig],dtype=np.int64)+vicon_m
 rv=np.array([v for _,v in rig])
 good=(np.linalg.norm(rv[:,:3],axis=1)>0)&(np.linalg.norm(rv[:,3:],axis=1)>.1)
 rt,ri=np.unique(rt[good],return_index=True);rv=rv[good][ri]
 rt=(rt-mid)/1e9
 slerp=Slerp(rt,R.from_quat(rv[:,3:]))
 def translate(t):
  return np.stack([np.interp(t,rt,rv[:,j]) for j in range(3)],axis=-1)
 def check_rig(t):
  i=np.searchsorted(rt,t).clip(1,len(rt)-1)
  return np.all((t>=rt[0])&(t<=rt[-1])&(rt[i]-rt[i-1]<=.030))
 out={}
 # Predeclare search only in the outer 0.65 s at endpoints and within
 # [3.35, 4.65] s on each flank; no interpolation across occlusion.
 for class_id in (1,0):
  rows=[]; stages=[]
  for wanted in (-12,-4,4,12):
   candidates=[]; stage=dict(candidate_cloud=0,time_pair=0,identity=0,box_geometry=0,point_support=0,depth_run=0,window_time=0)
   for t,p,src,b in cloud:
    if abs(t-(mid+wanted*10**9))>750e6:continue
    stage["candidate_cloud"]+=1
    raw=decode(p)
    good=np.isfinite(raw['xyz']).all(axis=1)
    x=raw['xyz'][good]@tl[:3,:3].T+tl[:3,3]; time=raw['ns'][good]
    g=x[:,2]>.3;x=x[g];time=time[g]
    median_s=int(np.median(time))
    lt,boxes,img_ns=min(labels,key=lambda c:abs(c[0]-t-median_s))
    if abs(lt-t-median_s)>50e6:continue
    stage["time_pair"]+=1
    box=[z for z in boxes if z[0]==class_id]
    if len(box)!=1:continue
    stage["identity"]+=1
    _,cx,cy,w,h=box[0]
    if not(.02<cx-w/2<cx+w/2<.98 and .025<cy-h/2 and cy+h/2<.99 and w>=.07 and h>=.25):continue
    stage["box_geometry"]+=1
    if bag_name!='static':
     point_t=((t-mid)+time.astype(np.int64))/1e9
     image_t=(lt-mid)/1e9
     if not check_rig(np.r_[point_t,image_t]):continue
     x_world=slerp(point_t).apply(x@tc[:3,:3].T+tc[:3,3])+translate(point_t)
     x_cam=(slerp(image_t).inv().apply(x_world-translate(image_t))-tc[:3,3])@tc[:3,:3]
    else:
     x_cam=x
    # Author boxes refer to undistorted export, confirmed by frame comparison.
    xy=(x_cam[:,:2]/x_cam[:,2:]*np.diag(k)[:2]+k[:2,2])/[346,260]
    # Inner upper body support: limiter is a fixed rule, not judged using Vicon.
    keep=(abs(xy[:,0]-cx)<=.23*w)&(xy[:,1]>=cy-.45*h)&(xy[:,1]<=cy-.12*h)
    if keep.sum()<8:continue
    stage["point_support"]+=1
    y=x_cam[keep];ns=time[keep]; world=x_world[keep] if bag_name!='static' else None
    # Keep the first dense depth run, dropping isolated foreground returns.
    order=np.argsort(y[:,2]); y=y[order];ns=ns[order]
    if world is not None:world=world[order]
    clusters=np.split(np.arange(len(y)),np.flatnonzero(np.diff(y[:,2])>.20)+1)
    ix=next((i for i in clusters if len(i)>=max(8,.30*len(y))),None)
    if ix is None:continue
    stage["depth_run"]+=1
    pos=np.median(y[ix],axis=0); tt=t+int(np.median(ns[ix]))
    q=(tt-mid)/1e9
    if abs(q-wanted)>.65 or not -12<=q<=12:continue
    stage["window_time"]+=1
    aligned=wr@(tc[:3,:3]@pos+tc[:3,3])+wt if world is None else np.median(world[ix],axis=0)
    pts=((y[ix]@tc[:3,:3].T+tc[:3,3])@wr.T+wt if world is None else world[ix])
    spread=1.4826*float(np.median(np.linalg.norm(pts[:,:2]-np.median(pts[:,:2],axis=0),axis=1)))

    candidates.append((abs(q-wanted),dict(wanted_s=wanted,t_s=q,cloud_to_label_ms=(tt-lt)/1e6,point_offsets_ms=(np.percentile(ns[ix],[0,50,100])/1e6).tolist(),n=len(ix),spread_m=spread,position=aligned.tolist(),image_minus_cloud_header_after_epoch_ms=(lt-t)/1e6)))
   rows.append(min(candidates,key=lambda v:v[0])[1] if candidates else None)
   stages.append(stage)
  out[str(class_id)]=dict(anchors=rows,stage_counts=stages)
 counts={a:sum(r is not None for r in rows["anchors"]) for a,rows in out.items()}
 chosen=str(planned_identity) if counts[str(planned_identity)]==4 else None
 return dict(bag_name=bag_name,target_elapsed_s=(mid-beg)/1e9,byte_range=byte,center_nominal_ns=mid,
     vicon_median_receive_minus_header_ns=vicon_m,selected_class=chosen,counts=counts,anchors=out)
if __name__=='__main__':
 a=run(sys.argv[1],float(sys.argv[2]),sys.argv[3],int(sys.argv[4]));private=json.dumps(a,sort_keys=True,indent=2)+'\n'
 lock=hashlib.sha256(private.encode()).hexdigest()
 if a['selected_class'] is not None:
  Path(f'{sys.argv[3]}_{sys.argv[2]}_anchor_lock_private.json').write_text(private)
 a.pop('center_nominal_ns')
 for z in a['anchors'].values():
  for r in z['anchors']:
   if r: r.pop('position')
 a['position_lock_sha256']=lock
 a['target_subject_pose_accessed']=False
 Path(f'{sys.argv[3]}_{sys.argv[2]}_corrected_support.json').write_text(json.dumps(a,sort_keys=True,indent=2)+'\n')
 print(a['counts'],a['selected_class'],[[round(r['t_s'],4),r['n'],round(r['cloud_to_label_ms'],2)] for r in a['anchors'].get(a['selected_class'],{}).get("anchors",[])])
 print('lock SHA-256',lock)
