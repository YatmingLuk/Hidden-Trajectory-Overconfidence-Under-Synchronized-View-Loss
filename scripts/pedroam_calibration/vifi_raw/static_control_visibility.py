"""Reproduce the Vi-Fi static control visibility audit, no participant tracks.
Run in a scratch directory containing same_take_depth_private.png, extracted by
the documented archive-prefix check. Requires numpy, scipy, laspy, lazrs, Pillow.
Only public airborne point-cloud nodes are requested; no coordinate input comes
from the assessed phones. Edge strips are illustrative visibility screens, not
landmarks or pose-fit controls.
"""
import concurrent.futures as cf, hashlib, io, json, math, pathlib, urllib.request
import laspy, numpy as np
ROOT='https://s3-us-west-2.amazonaws.com/usgs-lidar-public/USGS_Lidar_Point_Cloud_NJ_SdL5_2014_LAS_2015/'
B=np.array([-8286545,4942520,-25,-8286345,4942730,130],dtype=float)
cache=pathlib.Path('ept_cache')
cache.mkdir(exist_ok=True)
def get(path):
    local=cache/path.replace('/','_')
    if not local.is_file():
        req=urllib.request.Request(ROOT+path,headers={'User-Agent':'PMSD-static-surface-audit/1.0'})
        with urllib.request.urlopen(req,timeout=35) as response: bb=response.read()
        local.write_bytes(bb)
    return local.read_bytes()
meta=json.loads(get('ept.json'))
b=np.array(meta['bounds'])
def overlap(k):
    d,x,y,z=map(int,k.split('-'))
    s=(b[3:]-b[:3])*2.**-d
    l=b[:3]+s*np.array([x,y,z])
    return bool(np.all(l<=B[3:]) and np.all(l+s>=B[:3]))
todo=['0-0-0-0']; visited=set(); nodes={}
while todo:
    k=todo.pop()
    if k in visited:continue
    visited.add(k)
    j=json.loads(get(f'ept-hierarchy/{k}.json'))
    for h,n in j.items():
        if not overlap(h):continue
        if n==-1: todo.append(h)
        else:nodes[h]=n
print('hierarchy pages',len(visited),'nodes',len(nodes),'raw upper count',sum(nodes.values()),flush=True)
def load(k):
    raw=get(f'ept-data/{k}.laz'); la=laspy.read(io.BytesIO(raw))
    P=np.column_stack([la.x,la.y,la.z]); keep=np.all((P>=B[:3])&(P<=B[3:]),axis=1)
    v=np.column_stack([P[keep],la.classification[keep]])
    return v, {'node':k,'raw_points':len(P),'in_crop':len(v),'sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw)}
assert len(nodes)<120
with cf.ThreadPoolExecutor(max_workers=8) as p: out=list(p.map(load,sorted(nodes)))
P=np.vstack([v for v,_ in out]); np.savez_compressed('sandy_plaza_static.npz',points=P,box=B)
print('total in crop',len(P),'classification',dict(zip(*[x.tolist() for x in np.unique(P[:,3].astype(int),return_counts=True)])),flush=True)
with open('sandy_plaza_nodes.json','w') as f: json.dump([a for _,a in out],f,indent=2)

# Public state ortho crop, same extent and output grid on both dates.
import numpy as np
from scipy.spatial import cKDTree
from PIL import Image
p=np.load('sandy_plaza_static.npz',allow_pickle=False)['points']
v=np.c_[(p[:,0]+8286526)*900/156,(4942702.0133333337-p[:,1])*929/(4942702.0133333337-4942540.9866666673)]
ground=p[p[:,3]==2]; dd,ii=cKDTree(ground[:,:2]).query(p[:,:2],k=7)
height=p[:,2]-np.median(ground[ii,2],axis=1)
for key,rt in {'west_wing_plaza_edge':((355,225),(111,602)), 'north_wing_plaza_edge':((355,225),(595,396))}.items():
 a,b=map(np.array,rt); e=b-a; length=np.linalg.norm(e)
 q=v-a; along=q@e/length; across=np.abs(q@np.array([-e[1],e[0]])/length)
 keep=(along>=.12*length)&(along<=.88*length)&(across<14)&(dd[:,-1]<10)
 hist=np.histogram(height[keep],bins=[-np.inf,.4,6,15,np.inf])[0]
 mids=np.sort(along[keep&(height>.4)&(height<6)])
 print(key,'ROI support',int(keep.sum()),'bins <0.4,0.4-6,6-15,>=15',hist.tolist(),'middle_lateral_count',len(mids),'middle_span_px',round(float(np.ptp(mids)),1) if len(mids) else None)
D=np.array(Image.open('same_take_depth_private.png'))
regions={'left_building_corner':(60,260,60,265),'storefront':(180,405,475,1145),'forecourt':(510,665,40,640)}
for name,(r0,r1,c0,c1) in regions.items():
 z=D[r0:r1,c0:c1]; good=z>0
 print(name,'nonzero',int(good.sum()),'of',z.size,'percent',round(100*float(good.mean()),2),'median_depth_m',round(float(np.median(z[good]))/1000,3) if good.any() else None)
