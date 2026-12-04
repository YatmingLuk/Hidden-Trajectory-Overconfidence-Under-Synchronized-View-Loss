"""IdeaSpark S5 equal-budget sparse arm on F27's real matched support."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random

import numpy as np
import torch

from pmsd.design import budget, payload, sparse, SparseTooLarge, paired_score
from scripts.pmsd_native_sequence_pilot import EXPECTED, INPUT_SCALE, SEEDS, model_fit, setup, training, windows
from scripts.pmsd_tampere_reference_reveal import read, require_members
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import S3,S4,audit,embed

def build(grid,panel,walk,device,draw_index=0):
    A,B,_,W,_,y=panel
    # Counts use unaggregated rows. For every model, reuse this one seeded draw.
    seed_key=f"S5-public-r1|{walk}|{device}|{grid.start_ns}"
    if draw_index:
        seed_key+=f"|sensitivity-{draw_index}"
    seed=int.from_bytes(sha256(seed_key.encode()).digest(),"big")
    try:
        # The exact counter accepts truth-testable per-cell sequences.
        # Preserve raw multiplicity without exposing any signal values.
        ac={j:(None,)*len(v) for j,v in A.items()}
        bc={j:(None,)*len(v) for j,v in B.items()}
        total,draw=sparse(grid,W,ac,bc,Random(seed))
    except SparseTooLarge:
        return None,"exact_count_cap"
    if not total:
        return None,"empty_equal_budget_support"
    ma,mb=draw
    assert set(ma)&set(mb)=={grid.q}
    assert budget(A,ma)==budget(A,W) and budget(B,mb)==budget(B,W)
    base=embed(grid,A,B,W,W)[:,:4]
    # Match F26/F27 per-cell aggregation, but permit distinct A and B masks.
    def encode(a,b,am,bm):
        av={j:[] if j in am else [(float(x),) for x in a[j]] for j in grid.domain}
        bv={j:[] if j in bm or not len(b[j]) else
            [(float(np.std(np.linalg.norm(b[j],axis=1))),)] for j in grid.domain}
        return np.asarray(payload(grid,av,bv,am,bm,1,1))[:,:4]
    assert np.array_equal(base,encode(A,B,W,W))
    alt=encode(A,B,ma,mb)
    dirty_a={j:xs+1e6 if j in ma else xs for j,xs in A.items()}
    dirty_b={j:xs*1000+1e6 if j in mb else xs for j,xs in B.items()}
    assert np.array_equal(alt,encode(dirty_a,dirty_b,ma,mb))
    assert np.array_equal(base[grid.domain.index(grid.q)],alt[grid.domain.index(grid.q)])
    return (base,alt,y,total),None

def score(model,rows,pad):
    x=np.stack([[a,b] for a,b,*_ in rows])
    with torch.no_grad():
        xx=torch.tensor(x.reshape(-1,22,4)/INPUT_SCALE,dtype=torch.float32)
        pred=5*model(xx).sort(-1).values.numpy().reshape(-1,2,3).astype(float)
    y=np.asarray([q[2] for q in rows])
    out={}
    for label,h in (("raw",0),("S1_padded",pad)):
        vals=np.asarray([[paired_score(v+[-h,0,h],t) for v in pair] for pair,t in zip(pred,y,strict=True)])
        a,b=vals.mean(0)
        out[label]={"sync":a.tolist(),"sparse":b.tolist(),"sync_minus_sparse":(a-b).tolist(),
                    "coverage_minus_nominal":[float(q[0]-.9) for q in (a,b)]}
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","tampere"):
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    ar=read("results/pmsd_tampere_shared_support.json")
    require_members(args.tampere,"f11_manifest.json",ar["manifest"]["member_checks"])
    require_members(args.vienna,"r16_manifest.json",
        read("results/round16_vienna_score.json")["extraction"]["member_checks"])
    bases=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]
    d={n:setup(args.vienna,n) for n in EXPECTED}
    assert all(v[-1]["pass"] for v in d.values())
    src={n:windows(v,bases["archived_support"][n]) for n,v in d.items()}
    assert sum(map(len,src.values()))==28
    frozen=read("results/pmsd_tampere_sequence_replay.json")
    rows={}
    support={}
    for walk in (S3,S4):
        rows[walk]={d:[] for d in ("pixel","oneplus")}
        missing={d:Counter() for d in rows[walk]}
        def hook(grid,panels,devices,r,rp,qual):
            for d,panel in panels.items():
                ex,why=build(grid,panel,walk,d)
                if ex is None:
                    missing[d][why]+=1
                else:
                    rows[walk][d].append(ex)
        counts=audit(args.tampere,walk,collect_reveal_hook=hook)
        assert counts==ar["walks"][walk]
        support[walk]={}
        for d,rs in rows[walk].items():
            n=len(rs)+sum(missing[d].values())
            assert n==counts["windows"]["both_rover_brackets_fix"]
            support[walk][d]={"attempted":n,"eligible":len(rs),"missing":dict(missing[d]),
                             "legal_masks_min_max":[min(r[-1] for r in rs),max(r[-1] for r in rs)] if rs else None}
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    tr=training(src)
    out={}
    for seed in SEEDS:
        out[seed]={}
        for arch in ("transformer","bigru"):
            m=model_fit(arch,"full",seed,*tr)
            fx=frozen["results"][str(seed)][arch]["full"]
            assert state_digest(m)==fx["regenerated_state_sha256"]
            pad=fx["unchanged_ULISS_S1_pad_m"]
            out[seed][arch]={s:{d:score(m,v,pad) if v else None for d,v in by.items()} for s,by in rows.items()}
    print(json.dumps({"scope":"Native S5 sparse arm, frozen continuous-mask-trained model and pad",
        "support":support,"metric_order":["coverage","width_m","absolute_error_of_predictive_median_m","90pct_interval_score_m"],
        "results":out},indent=2,allow_nan=False))
if __name__=="__main__":
    main()

