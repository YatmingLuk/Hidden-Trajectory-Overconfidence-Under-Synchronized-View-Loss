"""F51: test-only replay on two predeclared 2023-08-01 Tampere handheld passes."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
from pmsd.design import Grid, budget
from pmsd.remote_zip import fetch_ranges
from pmsd.tampere import NS, brackets, reference, xy
from scripts.tampere_extract import PREFIX, SIZE
ARCHIVE_API="https://zenodo.org/api/records/8340005/files/Android_GNSS_Dataset_Hervanta.zip/content"
from scripts.tampere_cohort import S2
from scripts.pmsd_tampere_shared_support import actual_phone, device_panel, embed

BASE=Path(__file__).resolve().parents[2]
PASSES={
    "pixel7": ("GooglePixel7_20230801110405", "08-14-05"),
    "xiaomi11t": ("Xiaomi11T_20230801111451", "08-24-35"),
}
MEMBERS={k:(f"{PREFIX}/{S2}/raw/log_{n}.txt",
            f"{PREFIX}/{S2}/_reference/rover/NMND17420010S_2023-08-01_{r}.pos")
         for k,(n,r) in PASSES.items()}

def read(path):
    return json.loads(Path(path).read_text())

def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def support(root, download=False):
    names=[s for pair in MEMBERS.values() for s in pair]
    census=read(BASE/"results/round05_tampere_cohort.json")
    checks={x["path"]:x for x in census["source"]["member_checks"] if x["path"] in names}
    assert len(checks)==4
    for phone,rover in MEMBERS.values():
        assert census["streams"][Path(phone).name]["accepted_reference"]==Path(rover).name
    if download:
        assert {x["path"]:x for x in fetch_ranges(ARCHIVE_API,SIZE,names,root,max_bytes=100*1024**2)["member_checks"]}==checks
    for n,v in checks.items():
        assert digest(root/n)==v["sha256"]
    return checks

def panel(root,phone,rover):
    r,pos,quality=reference(root/rover)
    d=actual_phone(root/phone,pos[0])
    ref=xy(pos,pos[0])
    lo=max(r[0],d[0][0],d[2][0])
    hi=min(r[-1],d[0][-1],d[2][-1])
    counts=Counter()
    rows=[]
    for st in range((int(r[0])//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        if st<lo:
            continue
        counts["attempts"]+=1
        tm=st+12*NS
        ij=brackets(r,tm,1_250_000_000)
        if ij is None:
            counts["no_rover_midpoint_bracket"]+=1
            continue
        i,j=ij
        if not quality[i,0]==quality[j,0]==1:
            counts["nonfixed_rover_midpoint_bracket"]+=1
            continue
        yxy=ref[i] if i==j else ref[i]+(ref[j]-ref[i])*((tm-r[i])/(r[j]-r[i]))
        grid=Grid(st,st+24*NS,NS)
        built,reason=device_panel(d,grid,yxy)
        if built is None:
            counts[reason]+=1
            continue
        A,B,sh,W,_,y=built
        K=sorted(k for k in sh if -k in sh)
        if not K:
            counts["no_equal_magnitude_mirrored_pair"]+=1
            continue
        rows_by_arm={}
        for k in [0,*K]:
            V=W if not k else sh[k]
            assert budget(B,W)==budget(B,V) and grid.q in V and grid.q in W
            X=embed(grid,A,B,W,V)
            assert np.isfinite(X).all()
            assert np.array_equal(X,embed(grid,{i:a+1e5 if i in W else a for i,a in A.items()},
                                           {i:b*1e3+1e6 if i in V else b for i,b in B.items()},W,V))
            if k:
                assert np.array_equal(X[:,[0,2,4]],embed(grid,A,B,W,W)[:,[0,2,4]])
            rows_by_arm[k]=X[:,:4]
        counts["admitted"]+=1
        counts["signed_offsets"]+=len(K)
        rows.append((rows_by_arm,y))
    assert counts["attempts"]==sum(v for k,v in counts.items() if k not in ("attempts","signed_offsets"))
    return rows,{"counts":dict(counts),"gps_anchor_max_residual_ms":d[-1]}

def evaluate(panels,vienna,out):
    import csv
    import torch
    from scripts.pmsd_native_sequence_pilot import (EXPECTED,SEEDS,batch_predict,
         model_fit,setup,training,windows)
    from scripts.pmsd_real_neural_pilot import score
    from scripts.pmsd_tampere_sequence_replay import state_digest
    from scripts.pmsd_three_arm_fit import fit_inputs
    from scripts.pmsd_vienna_sparse_fit_support import preflight
    from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA,METRICS

    frozen=BASE/"results/pedroam_calibration/F47_three_block_calibration.json"
    assert digest(frozen)==F47_SHA
    cal={(r["seed"],r["architecture"],r["recipe"]):r for r in read(frozen)["results"]}
    ext={}
    assert preflight(vienna,ext)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    vs=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={n:windows(setup(vienna,n),vs[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plan={"continuous_only":training(src),"three_arm":fit_inputs(src,ext)}
    grouped=[]
    for seed in SEEDS:
        for arch in ("transformer","bigru"):
            for recipe,fit in plan.items():
                f=cal[seed,arch,recipe]
                m=model_fit(arch,"full",seed,*fit)
                assert state_digest(m)==f["state_sha256"],(seed,arch,recipe)
                for name,inputs in panels.items():
                    if not inputs:
                        continue
                    pred=batch_predict(m,inputs,"full")
                    pads={k:f[v] for k,v in (("s1","s1_pad_m"),("s1_p04","s1_p04_pad_m"),("three_block","three_group_pad_m"))}
                    z={k:score(pred,p) for k,p in pads.items()}
                    for side in ("earlier","later"):
                        for arm in ("sync","shifted","delta"):
                            assert len(set(a[side][arm][2] for a in z.values()))==1
                            grouped.append(dict(panel=name,walks=1,paired_windows=len(inputs),seed=seed,architecture=arch,
                                recipe=recipe,sign=side,arm=arm,**{f"{k}_{metric}":val for k,a in z.items()
                                  for metric,val in zip(METRICS,a[side][arm])}))
                print("matched frozen state",seed,arch,recipe,flush=True)
    assert len(grouped)==72*sum(bool(x) for x in panels.values())
    if grouped:
        with (out/"F51_grouped.csv").open("w",newline="") as fp:
            wr=csv.DictWriter(fp,fieldnames=list(grouped[0]))
            wr.writeheader()
            wr.writerows(grouped)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    p.add_argument("--vienna",type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    pr={"date":"2023-08-01","assessment_only":MEMBERS,"parameter_selection":"none",
        "planned_comparisons":["s1","s1_p04","three_block"],
        "support":"F11 individual phone endpoints; fixed rover target; both shift signs at common magnitude"}
    (a.out/"F51_registration.json").write_text(json.dumps(pr,indent=2)+"\n")
    checks=support(a.raw,a.download)
    data={}
    audit={}
    for n,files in MEMBERS.items():
        data[n],audit[n]=panel(a.raw,*files)
    result={"members":checks,"panels":audit}
    (a.out/"F51_support.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(audit,indent=2),flush=True)
    if a.vienna and any(data.values()):
        evaluate(data,a.vienna,a.out)

if __name__=="__main__":
    main()
