"""P03 S5: five pre-fixed sparse ranks on the unchanged F49/F58 support."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np
import torch
from scripts.pedroam_calibration.pmsd_f58_p03_sparse import (
    R, BASE, F47_SHA, PADS, METRICS, P03_SHA,
    prepare, compare, digest, read,
)
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

DRAWS=(0,1,2,3,4)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("archive","vienna","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    archive=read(R/"F49_P03_support.json")
    reference=read(R/"F58_p03_sparse.json")
    cached={}
    support={}
    for d in DRAWS:
        old,valid,s=prepare(a.archive,archive,draw_index=d)
        if d==0:
            original=old
            assert s==reference["support"]
        else:
            for (v,y),(prev,target) in zip(old,original,strict=True):
                assert y==target and list(v)==list(prev) and all(np.array_equal(v[k],prev[k]) for k in v)
        cached[d]=valid
        support[d]=s
        print("support",d,s["eligible"],s["missing"],flush=True)
    assert len(original)==31
    (a.out/"F59_support.json").write_text(json.dumps(support,indent=2,allow_nan=False)+"\n")
    pd=R/"F47_three_block_calibration.json"
    assert digest(pd)==F47_SHA
    with (R/"F49_P03_grouped_scores.csv").open(newline="") as f:
        anchors={(int(r["seed"]),r["architecture"],r["recipe"],r["sign"],r["arm"]):r for r in csv.DictReader(f)}
    orig_rank={(r["seed"],r["architecture"],r["recipe"]):r for r in reference["fit_aggregates"]}
    assert len(anchors)==48 and len(orig_rank)==12
    ex={}
    assert preflight(a.vienna,ex)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    old=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={n:windows(setup(a.vienna,n),old[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={"continuous_only":training(src),"three_arm":fit_inputs(src,ex)}
    rows=[]
    verified=0
    for f in read(pd)["results"]:
        k=(f["seed"],f["architecture"],f["recipe"])
        m=model_fit(k[1],"full",k[0],*plans[k[2]])
        assert state_digest(m)==f["state_sha256"]
        before=batch_predict(m,original,"full")
        for tag,pk in PADS.items():
            z=score(before,f[pk])
            for s in ("earlier","later"):
                for arm in ("sync","shifted"):
                    r=anchors[(*k,s,arm)]
                    assert int(r["windows"])==len(original)
                    np.testing.assert_allclose(z[s][arm],[float(r[f"{tag}_{x}"]) for x in METRICS],rtol=0,atol=1e-8)
                    verified+=1
        for d,v in cached.items():
            if not v:
                continue
            after=batch_predict(m,[({**original[i][0],0:x},y) for i,x,y,_ in v],"full")
            bypad={tag:compare(before,after,v,f[key]) for tag,key in PADS.items()}
            assert bypad["s1"]["sparse_minus_sync"][2]==bypad["s1_p04"]["sparse_minus_sync"][2]
            row=dict(seed=k[0],architecture=k[1],recipe=k[2],**bypad)
            if d==0:
                assert row==orig_rank[k]
            rows.append(dict(draw=d,windows=len(v),**row))
        print("verified",*k,flush=True)
    assert verified==96
    groups=defaultdict(list)
    fits=defaultdict(list)
    for row in rows:
        groups[row["recipe"],row["draw"]].append(row)
        fits[row["recipe"],row["architecture"],row["seed"]].append(row["s1"]["sparse_minus_sync"][2])
    summary={}
    for (recipe,d),rr in groups.items():
        assert len(rr)==6
        q=summary.setdefault(recipe,{})
        q[d]={pad:{field:dict(zip(METRICS,np.mean([r[pad][field] for r in rr],axis=0).tolist(),strict=True))
                   for field in ("sync","sparse","sparse_minus_sync")} for pad in PADS}
        q[d]["fit_means_with_lower_median_error"]=sum(r["s1"]["sparse_minus_sync"][2]<-1e-6 for r in rr)
        q[d]["fit_means_with_higher_median_error"]=sum(r["s1"]["sparse_minus_sync"][2]>1e-6 for r in rr)
        q[d]["windows"]=rr[0]["windows"]
    fit_sensitivity=[]
    for (recipe,arch,seed),y in sorted(fits.items()):
        fit_sensitivity.append(dict(recipe=recipe,architecture=arch,seed=seed,draws=len(y),
          mean_m=float(np.mean(y)),min_m=min(y),max_m=max(y),improves=sum(x<-1e-6 for x in y),
          worsens=sum(x>1e-6 for x in y)))
    out=dict(support=support,verified_f49_padded_cells=verified,
             draw0_matches_f58_fit_aggregates=True,summary_by_recipe_draw=summary,fit_sensitivity=fit_sensitivity,
             fits_by_draw=rows)
    (a.out/"F59_p03_sparse_sensitivity.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
