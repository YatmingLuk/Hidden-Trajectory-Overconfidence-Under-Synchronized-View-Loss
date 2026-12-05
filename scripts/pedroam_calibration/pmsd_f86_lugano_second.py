"""Freeze the first common-support s1 window without reading marker positions."""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path
import numpy as np
from . import pmsd_f85_lugano as f
from .pmsd_f84_lugano_readiness import get, ns


def configure_grid(anchor,offset):
    f.T0=anchor
    f.CENTER=anchor+offset+250_000_000+f.STEP*np.arange(9,dtype=np.int64)
    f.END=f.CENTER[-1]+f.STEP//2
    f.BG=anchor+8_000_000_000


def obtain(db):
    # The alignment origin uses the first marker header only, as for F84.
    anchor=min(ns(x.header) for m in get(db,'/tf') for x in m.transforms
               if x.header.frame_id=='world' and x.child_frame_id=='person_1')
    screen=[]
    for off in range(0,4_400_000_000,400_000_000):
        configure_grid(anchor,off)
        streams=f.observations(db)
        counts=[]
        usable=[]
        cells=[]
        selected=[]
        for i,stream in enumerate(streams):
            if i==1:
                stream=[(t,[g for g in gs if g[0]>=3 and g[1][0]>0]) for t,gs in stream]
            picks=[(t,g[0][1][:2]) for t,g in stream if g]
            selected.append(picks)
            counts.append([sum(1 for t,_ in stream if int(c)-f.STEP//2<=t<int(c)+f.STEP//2) for c in f.CENTER])
            group=[[p for t,p in picks if c-f.STEP//2<=t<c+f.STEP//2] for c in f.CENTER]
            usable.append([len(x) for x in group])
            cells.append([np.median(x,axis=0) if x else None for x in group])
        b=[sum(counts[1][j:j+5]) for j in (1,2,3)]
        bs=[sum(usable[1][j:j+5]) for j in (1,2,3)]
        screen.append({'start_grid_offset_ms':off//1_000_000,'native':counts,'valid':usable,
                       'B_deleted_native':b,'B_deleted_valid':bs})
        if not (all(min(n)>0 for n in usable) and len(set(b))==len(set(bs))==1):
            continue
        start,end=np.mean(np.asarray(cells)[:,[0,-1]],axis=0)
        chord=np.linalg.norm(end-start)
        axis=(end-start)/chord
        if chord<1e-6:
            continue
        aa,bb=(np.asarray(cells)-start)@axis
        W=set(range(2,7))
        pred_a,ij=f.predictor(aa,W)
        arms={'endpoints':{'center':float(chord/2),'used':[[0,8],[0,8]]}}
        for k,name in [(0,'sync'),(-1,'early'),(1,'late')]:
            V={j+k for j in W}
            pred_b,lm=f.predictor(bb,V)
            assert 4 in W&V and not ({0,8}&(W|V))
            arms[name]={'center':float((pred_a+pred_b)/2),'used':[ij,lm],
                        'deleted_records_and_cells':[[sum(counts[0][2:7]),5],[b[k+1],5]]}
        return {'screen':screen,'anchor':anchor,'offset':off,'arms':arms,'raw_counts':counts,
                'valid_counts':usable,'start':start.tolist(),'axis':axis.tolist(),'A_position':aa.tolist(),
                'B_position':bb.tolist(),'selected':[[[t,p.tolist()] for t,p in s] for s in selected],
                'chord':float(chord),
                'cross_sensor_cell_separation_min_max_m':list(map(float,[min(np.linalg.norm(np.asarray(cells)[0]-cells[1],axis=1)),max(np.linalg.norm(np.asarray(cells)[0]-cells[1],axis=1))]))}
    return {'screen':screen}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['lock','audit'])
    p.add_argument('bag',type=Path)
    p.add_argument('private_lock',type=Path)
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    with sqlite3.connect(args.bag.resolve().as_uri()+'?mode=ro',uri=True) as db:
        if args.stage=='lock':
            with args.private_lock.open('x') as fo:
                json.dump(obtain(db),fo,indent=2,allow_nan=False)
            print(hashlib.file_digest(args.private_lock.open('rb'),'sha256').hexdigest())
        else:
            lock=json.loads(args.private_lock.read_text())
            results={'screen':lock['screen']}
            if 'arms' in lock:
                def separation(z):
                    configure_grid(z['anchor'],z['offset'])
                    xy=[]
                    for stream in z['selected']:
                        xy.append([np.median([p for t,p in stream if int(c)-f.STEP//2<=t<int(c)+f.STEP//2],
                                             axis=0) for c in f.CENTER])
                    return np.linalg.norm(np.asarray(xy[0])-xy[1],axis=1).tolist()
                results['s1_cross_sensor_cell_separation_m']=separation(lock)
                results['disposition']='Unvalidated association: six grossly separated cells; no paired score admitted.'
            args.out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
