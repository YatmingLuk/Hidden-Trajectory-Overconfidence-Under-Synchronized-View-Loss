"""Native IdeaSpark S8 reveal with regenerated, hash-matched frozen F27 models."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import torch

from pmsd.reveal import ReferenceRecord, make_reveal
from scripts.pmsd_native_sequence_pilot import (EXPECTED, INPUT_SCALE, SEEDS,
    model_fit, setup, sha, training, windows)
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import (NS, S3, S4, audit, embed, nearest)

def read(path):
    return json.loads(Path(path).read_text())

def require_members(root, local, frozen):
    assert read(root/local)["member_checks"]==frozen
    assert all(sha(root/m["path"])==m["sha256"] for m in frozen)

def make_example(grid,panel,dev,r,rp,qual):
    A,B,_,W,u,y=panel
    g,p,*_=dev
    t=grid.start_ns+12*NS
    i,j=(nearest(g,int(t0)) for t0 in (grid.start_ns,grid.end_ns))
    exact=embed(grid,A,B,W,W)[:,:4]
    origin=p[i]
    length=float(np.linalg.norm(p[j]-origin))
    records=[]
    lo,hi=np.searchsorted(r,[grid.start_ns,grid.end_ns])
    for idx in range(lo,hi):
        ts=int(r[idx])
        if qual[idx,0]!=1 or grid.index(ts) not in W or grid.index(ts)==grid.q:
            continue
        value=float((rp[idx]-origin)@u-(ts-grid.start_ns)/(24*NS)*length)
        records.append(ReferenceRecord(ts,idx,(value,),True))
    a={k:[(float(x),) for x in A[k]] for k in grid.domain}
    b={k:[] if not len(B[k]) else
       [(float(np.std(np.linalg.norm(B[k],axis=1))),)] for k in grid.domain}
    base,alt,cells=make_reveal(grid,a,b,W,t,records,1,1)
    base=np.asarray(base)[:,:4]
    assert np.array_equal(base,exact)
    if alt is None:
        signs={int(np.sign(grid.index(rr.timestamp)-grid.q)) for rr in records}
        return None, "both" if not signs else "earlier" if -1 not in signs else "later"
    alt=np.asarray(alt)[:,:4]
    assert np.array_equal(base[:,[1,3]],alt[:,[1,3]])
    qrow=grid.domain.index(grid.q)
    assert np.array_equal(base[qrow],alt[qrow]) and not np.any(alt[qrow,[2,3]])
    diff=set(np.flatnonzero(np.any(base!=alt,axis=1)))
    assert diff=={grid.domain.index(k) for k in cells}
    chosen=[min((rr for rr in records if grid.index(rr.timestamp)==k),
            key=lambda rr:(abs(rr.timestamp-t),rr.annotation_rank)) for k in cells]
    x0,x1=chosen
    assert x0.timestamp<t<x1.timestamp
    fallback=x0.value[0]+(x1.value[0]-x0.value[0])*(t-x0.timestamp)/(x1.timestamp-x0.timestamp)
    dist_s=[abs(rr.timestamp-t)/NS for rr in chosen]
    return (base,alt,y,fallback,dist_s),None

def stats(before, after, true):
    e0=np.abs(before-true)
    e1=np.abs(after-true)
    d=e1-e0
    tol=1e-6
    return {"n":len(true),"mae_base_m":float(e0.mean()),"mae_reveal_m":float(e1.mean()),
            "delta_mae_m":float(d.mean()),
            "improved":int((d<-tol).sum()),"worsened":int((d>tol).sum()),
            "tied":int((np.abs(d)<=tol).sum()),
            "median_abs_prediction_change_m":float(np.median(np.abs(after-before)))}

def score(model,rows):
    x=np.stack([[a,b] for a,b,*_ in rows])
    with torch.no_grad():
        xx=torch.tensor(x.reshape(-1,22,4)/INPUT_SCALE,dtype=torch.float32)
        pred=5*model(xx).sort(-1).values[:,1].numpy().reshape(-1,2).astype(float)
    return stats(pred[:,0],pred[:,1],np.asarray([q[2] for q in rows]))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","tampere"):
        p.add_argument("--"+k,type=Path,required=True)
    q=p.parse_args()
    require_members(q.vienna,"r16_manifest.json",
        read("results/round16_vienna_score.json")["extraction"]["member_checks"])
    ar=read("results/pmsd_tampere_shared_support.json")
    require_members(q.tampere,"f11_manifest.json",ar["manifest"]["member_checks"])
    old=read("results/pmsd_tampere_sequence_replay.json")
    basis=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]
    inputs={n:setup(q.vienna,n) for n in EXPECTED}
    assert all(d[-1]["pass"] for d in inputs.values())
    src={n:windows(d,basis["archived_support"][n]) for n,d in inputs.items()}
    assert sum(map(len,src.values()))==28
    panels={}
    support={}
    interp={}
    for s in (S3,S4):
        panels[s]={k:[] for k in ("pixel","oneplus")}
        missing={k:Counter() for k in panels[s]}
        def collect(grid,qd,devices,r,rp,qual):
            for dev,panel in qd.items():
                ex,why=make_example(grid,panel,devices[dev],r,rp,qual)
                if ex is None:
                    missing[dev][why]+=1
                else:
                    panels[s][dev].append(ex)
        measured=audit(q.tampere,s,collect_reveal_hook=collect)
        assert measured==ar["walks"][s]
        support[s]={}
        interp[s]={}
        for d,rows in panels[s].items():
            attempted=len(rows)+sum(missing[d].values())
            assert attempted==measured["windows"]["both_rover_brackets_fix"]
            support[s][d]={"attempted":attempted,"eligible":len(rows),"missing":dict(missing[d]),
                "nearest_seconds_min_median_max_by_side":None if not rows else
                    np.quantile([ex[-1] for ex in rows],[0,.5,1],axis=0).T.tolist()}
            if rows:
                y=np.array([ex[2] for ex in rows])
                interp[s][d]=stats(np.zeros(len(y)),np.array([ex[3] for ex in rows]),y)
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    tr=training(src)
    results={}
    for seed in SEEDS:
        results[seed]={}
        for arch in ("transformer","bigru"):
            m=model_fit(arch,"full",seed,*tr)
            key=state_digest(m)
            assert key==old["results"][str(seed)][arch]["full"]["regenerated_state_sha256"],(seed,arch,key)
            results[seed][arch]={"state_sha256":key,"by_panel":{
                s:{d:score(m,rows) if rows else None for d,rows in by.items()} for s,by in panels.items()}}
    print(json.dumps({"scope":"S8 native-walk two-reference reveal, independent of main masked arms",
       "torch":torch.__version__,"support":support,"geometric_benchmark":interp,"results":results},
       indent=2,allow_nan=False))
if __name__=="__main__":
    main()

