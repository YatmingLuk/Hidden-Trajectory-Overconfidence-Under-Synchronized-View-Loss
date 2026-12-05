"""Sensor-only common-support screen followed by held-out scoring on a short window."""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path

import numpy as np

from . import pmsd_f85_lugano as f
from .pmsd_f84_lugano_readiness import H, get, ns

Q = 3
W = {2, 3, 4}
ASSOCIATION_M = .50
HALF_M = .40
ALPHA = .10
STRESS_MS = (-200, -67, 0, 67, 200)


def anchor_from_headers(db):
    frames = {}
    for m in get(db, '/tf'):
        for x in m.transforms:
            if x.header.frame_id == 'world' and x.child_frame_id.startswith('person_'):
                frames.setdefault(x.child_frame_id, []).append(ns(x.header))
    assert len(frames) == 1, 'this frozen protocol requires one marker track'
    frame, ts = next(iter(frames.items()))
    return min(ts), frame


def scan_window(db, anchor, offset, camera=2, scan_cap_m=5):
    f.T0 = anchor
    f.BG = anchor + 8_000_000_000
    f.CENTER = anchor + offset + 250_000_000 + f.STEP * np.arange(7, dtype=np.int64)
    f.END = int(f.CENTER[-1]) + f.STEP//2
    assert f.END <= f.BG
    native, valid, cells = [], [], []
    for i,s in enumerate(f.observations(db,camera=camera,scan_cap_m=scan_cap_m)):
        if i == 1:
            s = [(t,[g for g in gs if g[0]>=3 and g[1][0]>0]) for t,gs in s]
        groups = [[gs for t,gs in s if c-f.STEP//2 <= t < c+f.STEP//2] for c in f.CENTER]
        n = [len(g) for g in groups]
        observations = [[gs[0][1][:2] for gs in g if gs] for g in groups]
        native.append(n)
        valid.append([len(x) for x in observations])
        cells.append([np.median(x,axis=0) if x else None for x in observations])
    separations = [None if a is None or b is None else float(np.linalg.norm(a-b)) for a,b in zip(*cells)]
    costs = [[sum(counts[1][i:i+3]) for i in (1,2,3)] for counts in (native,valid)]
    screen = dict(offset_ms=offset//1_000_000, native=native, valid=valid, separation_m=separations,
                  B_deleted_native=costs[0], B_deleted_valid=costs[1])
    if any(a is None or a>ASSOCIATION_M for a in separations) or any(len(set(x))!=1 for x in costs):
        return screen,None
    cells = np.asarray(cells)
    start,end = np.mean(cells[:,[0,-1]],axis=0)
    distance = np.linalg.norm(end-start)
    if distance<.01:
        return screen,None
    axis = (end-start)/distance
    xy = (cells-start)@axis
    def interp(v,m):
        visible=set(range(7))-m
        lo=max(i for i in visible if i<Q)
        hi=min(i for i in visible if i>Q)
        assert Q not in visible
        return float((v[lo]*(hi-Q)+v[hi]*(Q-lo))/(hi-lo)), [lo,hi]
    a, idx_a = interp(xy[0],W)
    arms={'endpoints':{'center':float(distance/2),'brackets':[[0,6],[0,6]]}}
    for name,k in [('sync',0),('early',-1),('late',1)]:
        v={i+k for i in W}
        assert Q in W&v and not ({0,6}&(W|v))
        b, idx_b=interp(xy[1],v)
        for seq,mask,pred in [(xy[0],W,a),(xy[1],v,b)]:
            alter=seq.copy()
            alter[list(mask)]=1e8
            assert interp(alter,mask)[0]==pred
        arms[name]={'center':(a+b)/2,'brackets':[idx_a,idx_b],
                    'delete_native':[sum(native[0][j] for j in W),costs[0][k+1]],
                    'delete_valid':[sum(valid[0][j] for j in W),costs[1][k+1]],
                    'delete_cells':[3,3]}
    return screen, dict(anchor=anchor,center_ns=f.CENTER.tolist(),start=start.tolist(),
                        axis=axis.tolist(),arms=arms,sync_B=interp(xy[1],W)[0])


def lock(db,mode,camera=2,scan_cap_m=5):
    anchor, frame=anchor_from_headers(db)
    supports=[]
    # s1: earliest passing short window. s2: center-trim the original F85
    # support by one cell on both sides, retaining the original query instant.
    offsets=range(0,4_400_000_000,400_000_000) if mode!='s2_trim' else [400_000_000]
    for off in offsets:
        evidence,candidate=scan_window(db,anchor,off,camera=camera,scan_cap_m=scan_cap_m)
        supports.append(evidence)
        if candidate:
            if frame != 'person_1':
                candidate['reference_frame'] = frame
            return {'supports':supports,'chosen':candidate,'mode':mode}
    return {'supports':supports,'chosen':None,'mode':mode}


def evaluate(db, obj):
    f87=dict(window_support=obj['supports'],mode=obj['mode'])
    x=obj.get('chosen')
    if not x:
        return f87
    frame=x.get('reference_frame','person_1')
    tracks={'chair':[],frame:[]}
    for m in get(db,'/tf'):
        for v in m.transforms:
            if v.header.frame_id=='world' and v.child_frame_id in tracks:
                tracks[v.child_frame_id].append((ns(v.header),H(v.transform)))
    base=np.stack([y for _,y in tracks['chair']])
    pivot=base[np.argmin(np.linalg.norm(base[:,:3,3]-np.median(base[:,:3,3],axis=0),axis=1))]
    track=sorted(tracks[frame],key=lambda a:a[0])
    ts=np.array([t-x['anchor'] for t,_ in track],dtype=np.int64)
    xy=np.stack([(pivot[:3,:3].T@(tf[:3,3]-pivot[:3,3]))[:2] for _,tf in track])
    y=(xy-x['start'])@x['axis']
    at=x['center_ns'][Q]-x['anchor']

    def point(i):
        assert ts[0]<=i<=ts[-1]
        return float(np.interp(i,ts,y))

    def score(m,v):
        e=abs(m-v)
        return {'point_error_m':e,'covers':e<=HALF_M,'width_m':2*HALF_M,
                'interval_score_m':2*HALF_M+2/ALPHA*max(0,e-HALF_M)}

    f87['arms_without_centers']={k:{a:b for a,b in v.items() if a!='center'} for k,v in x['arms'].items()}
    results={}
    reveal=[]
    for c in (Q-1,Q+1):
        time=x['center_ns'][c]-x['anchor']
        j=np.flatnonzero((ts>=time-f.STEP//2)&(ts<time+f.STEP//2))
        if len(j):
            reveal.append(int(j[np.argmin(abs(ts[j]-at))]))
    for shift in STRESS_MS:
        value=point(at+shift*1_000_000)
        arms={k:score(v['center'],value) for k,v in x['arms'].items()}
        delta={n:arms[n]['point_error_m']-arms['sync']['point_error_m'] for n in ('early','late','endpoints')}
        separate=None
        if len(reveal)==2:
            mid=(float(np.mean(y[reveal]))+x['sync_B'])/2
            separate=abs(mid-value)-arms['sync']['point_error_m']
        results[str(shift)]={'arms':arms,'delta_vs_sync_m':delta,'separate_flank_delta_vs_sync_m':separate}
    f87['scores_by_reference_stress_ms']=results
    return f87


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['lock','score'])
    p.add_argument('mode',choices=['s1','s2_trim','s3'])
    p.add_argument('bag',type=Path)
    p.add_argument('private_lock',type=Path)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    with sqlite3.connect(a.bag.resolve().as_uri()+'?mode=ro',uri=True) as db:
        if a.stage=='lock':
            with a.private_lock.open('x') as fh:
                json.dump(lock(db,a.mode),fh,allow_nan=False,indent=2)
            print(hashlib.file_digest(a.private_lock.open('rb'),'sha256').hexdigest())
        else:
            obj=json.loads(a.private_lock.read_text())
            assert obj['mode']==a.mode
            a.out.write_text(json.dumps(evaluate(db,obj),allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
