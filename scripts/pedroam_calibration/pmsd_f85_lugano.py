"""Sensor-only foreground extraction followed by an independent, held-out score."""
import argparse
import hashlib
import json
import sqlite3
import struct
from pathlib import Path

import numpy as np
from scipy import ndimage
from .pmsd_f84_lugano_readiness import get, H, ns, ty

T0 = 1720161108346985728
STEP = 400_000_000
CENTER = T0 + 250_000_000 + STEP * np.arange(9, dtype=np.int64)
END = CENTER[-1] + STEP//2
BG = T0 + 8_000_000_000

def observations(db, camera=2, scan_cap_m=5):
    static = {x.child_frame_id:(x.header.frame_id,H(x.transform))
              for m in get(db,'/tf_static') for x in m.transforms}
    def local(name):
        if name == 'chair':
            return np.eye(4)
        parent, tf = static[name]
        return local(parent) @ tf
    info = get(db,f'/camera_{camera}/depth/camera_info')[0]
    P = np.array(info.p).reshape(3,4)
    assert np.allclose(P[:,3], 0)
    i, name = db.execute("SELECT id,type FROM topics WHERE name=?",(f"/camera_{camera}/depth/image_rect_raw",)).fetchone()
    def depth_frames():
        for raw, in db.execute('SELECT data FROM messages WHERE topic_id=? ORDER BY timestamp',[i]):
            sec,nano = struct.unpack_from('<iI',raw,4)
            t = sec*10**9+nano
            if CENTER[0]-STEP//2 <= t < END or t >= BG:
                im = ty.deserialize_cdr(raw,name)
                assert im.encoding == '16UC1' and not im.is_bigendian
                yield t, np.frombuffer(im.data,dtype='<u2').reshape(im.height,im.step//2)[:im.height:4,:im.width:4].copy()
    frames = list(depth_frames())
    b = np.stack([a for t,a in frames if t >= BG]).astype(float)
    def med_bg(b, valid):
        a=np.ma.array(b,mask=~valid)
        return np.ma.median(a,axis=0).filled(np.inf)
    b = med_bg(b,b>0)
    td=local(info.header.frame_id)
    depth=[]
    for t,a in frames:
        if t>=END: continue
        z=a*0.001
        fg=(z>=.3)&(z<=5)&(a+220<b)
        lab,n=ndimage.label(ndimage.binary_opening(fg))
        groups=[]
        for j in np.argsort(np.bincount(lab.ravel())[1:])[::-1][:4]+1:
            v,u=np.where(lab==j)
            if len(v)<30: continue
            zp=z[v,u]
            opt=np.stack([(4*u-P[0,2])*zp/P[0,0],(4*v-P[1,2])*zp/P[1,1],zp],axis=1)
            chair=opt @ td[:3,:3].T+td[:3,3]
            groups.append((len(v), np.median(chair,axis=0)))
        depth.append((t,groups))
    scans=get(db,'/scan')
    s0=scans[0]; a=s0.angle_min+np.arange(len(s0.ranges))*s0.angle_increment
    directions=np.stack([np.cos(a),np.sin(a),np.zeros_like(a)],axis=1)
    for s in scans: assert s.angle_min==s0.angle_min and s.angle_increment==s0.angle_increment and len(s.ranges)==len(a)
    b=np.stack([s.ranges for s in scans if ns(s.header)>=BG])
    b=med_bg(b,np.isfinite(b)&(b>=s0.range_min)&(b<=s0.range_max))
    ts=local(s0.header.frame_id)
    lidar=[]
    for s in scans:
        t=ns(s.header)
        if not CENTER[0]-STEP//2<=t<END: continue
        r=np.asarray(s.ranges)
        fg=np.flatnonzero(np.isfinite(r)&(r>=s.range_min)&(r<=min(scan_cap_m,s.range_max))&(r+.16<b))
        groups=[]
        projected=r[fg,None]*directions[fg]
        cuts=np.flatnonzero((np.diff(fg)>2)|(np.linalg.norm(np.diff(projected,axis=0),axis=1)>.16))+1
        for ids in np.split(fg,cuts):
            if len(ids)<2: continue
            chair=(r[ids,None]*directions[ids])@ts[:3,:3].T+ts[:3,3]
            if np.linalg.norm(np.ptp(chair,axis=0)) <= .8:
                groups.append((len(ids),np.median(chair,axis=0)))
        lidar.append((t,sorted(groups,key=lambda g:-g[0])))
    return depth,lidar

def predictor(obs, hidden):
    q = 4
    visible = sorted(set(range(len(obs))) - set(hidden))
    assert q not in visible
    i = max(k for k in visible if k < q)
    j = min(k for k in visible if k > q)
    return (obs[i]*(j-q) + obs[j]*(q-i))/(j-i), [i,j]


def lock_inputs(db):
    streams = observations(db)
    cells, counts, selected=[], [], []
    for ix, stream in enumerate(streams):
        counts.append([int(sum(c-STEP//2<=t<c+STEP//2 for t,_ in stream)) for c in CENTER])
        picks=[]
        for t, groups in stream:
            if ix == 1:
                # Restrict to forward scan clusters; suppress posterior clutter.
                groups=[g for g in groups if g[0]>=3 and g[1][0]>0]
            assert groups, (ix,t)
            picks.append((t,groups[0][1][:2]))
        selected.append(picks)
        groups=[[pos for t,pos in picks if c-STEP//2<=t<c+STEP//2] for c in CENTER]
        assert counts[-1]==list(map(len,groups))
        cells.append(np.stack([np.median(p,axis=0) for p in groups]))
    start,end=np.mean([c[[0,-1]] for c in cells],axis=0)
    chord=np.linalg.norm(end-start)
    u=(end-start)/chord
    x=[(z-start)@u for z in cells]
    W=set(range(2,7))
    A,I=predictor(x[0],W)
    arms={'endpoints': {'center':float(chord/2),'used': [[0,8],[0,8]]}}
    assert counts==[[5,6,6,6,6,6,6,6,6],[8,6,6,6,6,6,6,6,6]]
    for k,name in [(0,'sync'),(-1,'early'),(1,'late')]:
        V={i+k for i in W}
        assert 4 in W&V and not ({0,8}&(W|V))
        assert sum(counts[0][j] for j in W)==sum(counts[1][j] for j in V)==30
        b,J=predictor(x[1],V)
        # Changing a suppressed feature cannot change its arm prediction.
        for v,mask,pred in [(x[0],W,A),(x[1],V,b)]:
            mutant=v.copy()
            mutant[list(mask)]=1e10
            assert predictor(mutant,mask)[0]==pred
        arms[name]={'center':float((A+b)/2),'used':[I,J],'B_revealed_inside_A_gap':sorted(W-V),
                    'deleted_records_and_cells':[[30,len(W)],[30,len(V)]]}
    return {'arms':arms,'raw_counts':counts,'start':start.tolist(),'axis':u.tolist(),
            'chord':float(chord),'selected':[[[t,p.tolist()] for t,p in s] for s in selected],
            'A_position':x[0].tolist(),'B_position':x[1].tolist()}


def score(db, locked, reveal=False):
    # Only this stage reads the target-marker ROS transforms.
    gt={'chair':[],'person_1':[]}
    for m in get(db,'/tf'):
        for x in m.transforms:
            if x.header.frame_id=='world' and x.child_frame_id in gt:
                gt[x.child_frame_id].append((ns(x.header),H(x.transform)))
    base=np.stack([x for _,x in gt['chair']])
    center=np.median(base[:,:3,3],axis=0)
    body=base[np.argmin(np.linalg.norm(base[:,:3,3]-center,axis=1))]
    ref=sorted(gt['person_1'],key=lambda z:z[0])
    t=np.array([n-T0 for n,_ in ref],dtype=np.int64)
    y=(np.stack([(body[:3,:3].T@(g[:3,3]-body[:3,3]))[:2] for _,g in ref])-locked['start'])@locked['axis']
    def label(n):
        assert t[0] <= n <= t[-1]
        return float(np.interp(n,t,y))
    # Arm-independent phase check: first +0.50 m from each stream's own
    # initial stable level (through 0.85s); proxies are not the same body point.
    def first_half_meter(tt, yy):
        yy=yy-np.median(yy[tt<=850_000_000])
        j=next(i for i,v in enumerate(yy) if v>=.5)
        assert j>0
        return (tt[j-1]+(tt[j]-tt[j-1])*(.5-yy[j-1])/(yy[j]-yy[j-1]))/1e9
    phase={'marker':first_half_meter(t,y)}
    for name, samples in zip(('depth','lidar'),locked['selected']):
        tt=np.array([n-T0 for n,_ in samples])
        yy=(np.array([p for _,p in samples])-locked['start'])@locked['axis']
        phase[name]=first_half_meter(tt,yy)
    shifts_ms=[-200,-67,0,67,200]
    h=.4
    def arm(m, val):
        e=abs(m-val)
        return dict(abs_error_m=e,covered=e<=h,width_m=2*h,interval_score_m=2*h+20*max(0,e-h))
    scored={}
    for shift in shifts_ms:
        true=label(int(CENTER[4]-T0)+shift*1_000_000)
        a={k:arm(v['center'],true) for k,v in locked['arms'].items()}
        scored[str(shift)]={'arms':a,'shift_minus_sync_abs_error_m':{k:a[k]['abs_error_m']-a['sync']['abs_error_m'] for k in ('early','late')},
                            'arm_minus_endpoint_abs_error_m':{k:a[k]['abs_error_m']-a['endpoints']['abs_error_m'] for k in ('sync','early','late')}}
    result={'walks':1,'windows':1,'native_counts_before_mask':locked['raw_counts'],
            'arm_centers_relative_to_shared_synchronous_center_m':{k:v['center']-locked['arms']['sync']['center'] for k,v in locked['arms'].items()},
            'arm_input_cells':{k:v['used'] for k,v in locked['arms'].items()},
            'native_and_occupied_counts_deleted':{k:v['deleted_records_and_cells'] for k,v in locked['arms'].items() if k!='endpoints'},
            'phase_crossing_s':phase,
            'label_stress_ms':scored}
    if reveal:
        # S8-style diagnostic, excluded from the main pair. Use actual
        # nearest marker times inside each separately selected cell.
        indices=[]
        for c in (3,5):
            off=CENTER[c]-T0
            options=np.flatnonzero((t>=off-STEP//2)&(t<off+STEP//2))
            indices.append(int(options[np.argmin(np.abs(t[options]-(CENTER[4]-T0)))]))
        assert all(abs(t[j]-(CENTER[c]-T0))<STEP//2 for j,c in zip(indices,(3,5)))
        a=locked['A_position'].copy()
        a[3],a[5]=[float(y[j]) for j in indices]
        ap,_=predictor(a,{2,4,6})
        bp,_=predictor(locked['B_position'],set(range(2,7)))
        m=(ap+bp)/2
        result={'flank_cells':[3,5], 'target_cell':4,
                'reference_native_sample_offset_ms':[(int(t[j])-int(CENTER[c]-T0))/1e6 for j,c in zip(indices,(3,5))],
                'reveal_minus_synchronized_abs_error_m':{
                   str(s):arm(m,label(int(CENTER[4]-T0)+s*1_000_000))['abs_error_m']
                   -scored[str(s)]['arms']['sync']['abs_error_m'] for s in shifts_ms}}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['lock','score','reveal'])
    parser.add_argument('bag',type=Path)
    parser.add_argument('private_lock',type=Path)
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    with sqlite3.connect(args.bag.resolve().as_uri()+'?mode=ro',uri=True) as db:
        if args.stage=='lock':
            value=lock_inputs(db)
            with args.private_lock.open('x') as f:
                json.dump(value,f,indent=2,allow_nan=False)
            print(hashlib.file_digest(args.private_lock.open('rb'),'sha256').hexdigest())
        else:
            assert args.out
            result=score(db,json.loads(args.private_lock.read_text()),args.stage=='reveal')
            args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
