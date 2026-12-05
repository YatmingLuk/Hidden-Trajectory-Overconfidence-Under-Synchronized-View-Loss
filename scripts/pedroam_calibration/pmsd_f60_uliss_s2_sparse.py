"""S5 sparse-draw sensitivity on the 26 fixed F48 ULISS S2 windows."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import numpy as np
import torch
from pmsd.design import Grid, block, offsets
from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import BASE, digest, read
from scripts.pedroam_calibration.pmsd_f58_p03_sparse import PADS, compare
from scripts.pmsd_native_sequence_pilot import (
    ARCHIVE, README, EXPECTED, batch_predict, model_fit, setup, take_uliss, training, windows,
)
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_sparse_arm import build
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight
from scripts.uliss_external_score import cohorts, prepare
from scripts.uliss_moving_score import moving_align
from scripts.vienna_score import NS, cells, nearest, target

R=BASE/"results/pedroam_calibration"
PASSES=(4,5,6)
DRAWS=(0,1,2,3,4)

def prepare_sparse(data,expected,walk):
    g,a,r,pe,re,acc,eligible,dual,_,_=data
    out={i:[] for i in DRAWS}
    failures={i:Counter() for i in DRAWS}
    n=0
    for s in sorted(eligible):
        i,j=(nearest(g,int(t)) for t in (s,s+24*NS))
        if i is None or j is None:
            continue
        grid=Grid(s,s+24*NS,NS)
        origin=pe[i]
        chord=pe[j]-origin
        length=np.linalg.norm(chord)
        if length<2:
            continue
        u=chord/length
        A=cells(g,(pe-origin)@u-(g-s)/(24*NS)*length,grid)
        B=cells(a,acc,grid)
        W=block(grid,10)
        os=offsets(grid,W,{j:[()]*len(v) for j,v in B.items()})
        mirrors=[k for k in sorted(os) if -k in os]
        if not mirrors:
            continue
        assert s in dual
        yy=float(target(r,re,s+12*NS,origin,u)-length/2)
        x,y=expected[n]
        assert yy==y and list(x)==[0,*mirrors]
        for d in DRAWS:
            z,reason=build(grid,(A,B,None,W,u,y),"ULISS-S2",walk,draw_index=d)
            if z is None:
                failures[d][reason]+=1
            else:
                before,after,check_y,nlegal=z
                assert np.array_equal(before,x[0]) and y==check_y
                out[d].append((n,after,y,nlegal))
        n+=1
    assert len(expected)==n
    support={}
    for d in DRAWS:
        v=out[d]
        assert len(v)+sum(failures[d].values())==n
        assert [(q[0],q[-1]) for q in v]==[(q[0],q[-1]) for q in out[0]],(walk,d)
        support[d]=dict(attempted=n,eligible=len(v),missing=dict(failures[d]),
            legal_mask_count_min_max=[min(q[-1] for q in v),max(q[-1] for q in v)] if v else None)
    return out,support

def run_compare(model,original,before,rows,p):
    if not rows:
        return None
    after=batch_predict(model,[({**original[i][0],0:xx},y) for i,xx,y,_ in rows],"full")
    return {name:compare(before,after,rows,pad) for name,pad in p.items()}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("uliss","archive","readme","vienna","out"):
        p.add_argument("--"+name,required=True,type=Path)
    q=p.parse_args()
    assert digest(q.archive)==ARCHIVE and digest(q.readme)==README
    q.out.mkdir(parents=True,exist_ok=True)
    h=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    walks=take_uliss(q.uliss,PASSES,h,"S2")
    assert sum(map(len,walks.values()))==26
    original=[]; new={d:{} for d in DRAWS}; support={}
    for n in PASSES:
        person,key=cohorts(n)
        assert person=="S2"
        kw=dict(align=moving_align,guard_early=True) if n!=6 else {}
        frame,data=prepare(q.uliss,n,**kw)
        assert frame["gate"]=="pass"
        rr,s=prepare_sparse(data,walks[key],key)
        first=len(original)
        original+=walks[key]
        support[key]=s
        for d in DRAWS:
            new[d][key]=[(i+first,x,y,k) for i,x,y,k in rr[d]]
        print(key,s[0],flush=True)
    assert len(original)==26
    (q.out/"F60_support.json").write_text(json.dumps(support,indent=2,allow_nan=False)+"\n")
    pad=R/"F47_three_block_calibration.json"
    assert digest(pad)==F47_SHA
    with (R/"F48_grouped_holdout_scores.csv").open(newline="") as f:
        anchors={(int(r["seed"]),r["architecture"],r["recipe"],r["sign"],r["arm"]):r
                 for r in csv.DictReader(f) if r["panel"]=="ULISS_S2"}
    assert len(anchors)==48
    e={}
    assert preflight(q.vienna,e)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    src={n:windows(setup(q.vienna,n),h["vienna_r16"]["archived_support"][n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={"continuous_only":training(src),"three_arm":fit_inputs(src,e)}
    nverify=0
    rows=[]
    for f in read(pad)["results"]:
        k=f["seed"],f["architecture"],f["recipe"]
        model=model_fit(k[1],"full",k[0],*plans[k[2]])
        assert state_digest(model)==f["state_sha256"]
        before=batch_predict(model,original,"full")
        pads={j:f[v] for j,v in PADS.items()}
        for tag,h in pads.items():
            v=score(before,h)
            for sign in ("earlier","later"):
                for arm in ("sync","shifted"):
                    old=anchors[(*k,sign,arm)]
                    assert int(old["test_windows"])==len(original)
                    np.testing.assert_allclose(v[sign][arm],[float(old[f"{tag}_{x}"]) for x in METRICS],rtol=0,atol=1e-8)
                    nverify+=1
        for d,v in new.items():
            allv={**v,"all":sum(v.values(),[])}
            for key,vv in allv.items():
                z=run_compare(model,original,before,vv,pads)
                if z is not None:
                    assert z["s1"]["sparse_minus_sync"][2]==z["s1_p04"]["sparse_minus_sync"][2]
                rows.append(dict(seed=k[0],architecture=k[1],recipe=k[2],draw=d,walk=key,windows=len(vv),metrics=z))
        print("verified",*k,flush=True)
    assert nverify==96 and len(rows)==240
    pooled=defaultdict(list)
    for z in rows:
        pooled[z["walk"],z["recipe"],z["draw"]].append(z)
    grouped={}
    for (walk,recipe,draw),v in pooled.items():
        assert len(v)==6 and len({x["windows"] for x in v})==1
        agg=dict(windows=v[0]["windows"],fits=6)
        for tag in PADS:
            agg[tag]=None if not agg["windows"] else {
                field:dict(zip(METRICS,np.mean([x["metrics"][tag][field] for x in v],axis=0).tolist(),strict=True))
                for field in ("sync","sparse","sparse_minus_sync")}
        grouped.setdefault(walk,{}).setdefault(recipe,{})[draw]=agg
    result=dict(archive_sha256=ARCHIVE,readme_sha256=README,verified_F48_padded_cells=nverify,
            support_by_walk_draw=support,rank_policy="S5-public-r1|ULISS-S2|TEST_XX|grid.start_ns; draw 0–4",
            grouped=grouped)
    (q.out/"F60_uliss_s2_sparse.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    fit_rows=[]
    for row in rows:
        r={k:v for k,v in row.items() if k!="metrics"}
        for tag in PADS:
            z=row["metrics"][tag] if row["metrics"] else None
            for key in ("window_median_error_improved","window_median_error_worsened"):
                r[tag+"_"+key]=z[key] if z else None
            for m,x in zip(METRICS,z["sparse_minus_sync"] if z else [None]*4,strict=True):
                r[tag+"_delta_"+m]=x
        fit_rows.append(r)
    with (q.out/"F60_fit_draw_deltas.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(fit_rows[0]))
        w.writeheader()
        w.writerows(fit_rows)


if __name__=="__main__":
    main()
