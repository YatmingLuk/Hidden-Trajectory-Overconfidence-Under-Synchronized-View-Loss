"""F53: attribute the F52/F48 two-pad score contrast without changing either holdout."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np
import torch

from pmsd.design import paired_score
from pmsd.remote_zip import fetch_ranges
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import (
    ARCHIVE_API, BASE, SIZE, digest, panel, read,
)
from scripts.pedroam_calibration.pmsd_f52_campus_holdouts import MEMBERS, source
from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from scripts.pmsd_native_sequence_pilot import EXPECTED, SEEDS, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import padded, score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import S3, audit, members
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

R = BASE/"results/pedroam_calibration"
PANELS = {"campus": ("F52_grouped.csv", "oneplus_nord2", 7),
          "hervanta": ("F48_grouped_holdout_scores.csv", S3+"/oneplus", 33)}
PADS = dict(s1="s1_pad_m", s1_p04="s1_p04_pad_m", three_block="three_group_pad_m")
SIGNS = {"earlier": -1, "later": 1}
ARMS = ("sync", "shifted")
# The diagnostic uses F52's two compared pads; three-pad replay parity is still mandatory.

def panels(root, campus, download):
    historic=read(BASE/"results/pmsd_tampere_shared_support.json")
    names=set(members(S3).values())
    checks={m["path"]:m for m in historic["manifest"]["member_checks"] if m["path"] in names}
    assert len(checks)==3
    if download:
        got=fetch_ranges(ARCHIVE_API,SIZE,sorted(names),root,max_bytes=100*1024**2)["member_checks"]
        assert {m["path"]:m for m in got}==checks
    assert all(digest(root/n)==m["sha256"] for n,m in checks.items())
    fixed={}
    assert audit(root,S3,collect_fixed=fixed)==historic["walks"][S3]
    cc=source(campus,download)
    xx,support=panel(campus,*MEMBERS["oneplus_nord2"])
    assert support==read(R/"F52_support.json")["panels"]["oneplus_nord2"]
    result={"campus":xx,"hervanta":fixed["oneplus"]}
    assert all(len(v)==PANELS[k][2] for k,v in result.items())
    return result,checks,cc

def old_cells():
    all_rows={}
    for k,(fn,panel_name,_) in PANELS.items():
        with (R/fn).open(newline="") as fp:
            for r in csv.DictReader(fp):
                if r["panel"]==panel_name and r["arm"] in ARMS:
                    key=(k,int(r["seed"]),r["architecture"],r["recipe"],r["sign"],r["arm"])
                    assert key not in all_rows
                    all_rows[key]=r
    assert len(all_rows)==96
    return all_rows

def parts(q,y,wide,tight):
    a,b=(paired_score(padded(q,p),y) for p in (wide,tight))
    dw=b[1]-a[1]
    raw=max(0.,q[0]-y,y-q[2])
    penalty=20.*(max(0.,raw-tight)-max(0.,raw-wide))
    delta=b[3]-a[3]
    assert wide>=tight and a[0]>=b[0] and a[2]==b[2]
    assert np.isclose(delta,dw+penalty,atol=1e-10,rtol=0)
    return (dw,penalty if not a[0] else 0.,penalty if a[0] and not b[0] else 0.,
            a[0]-b[0],delta)

def components(batch,f,sign,arm):
    out=[]
    for pred,y in batch:
        keys=[0] if arm=="sync" else [k for k in pred if k*sign>0]
        assert keys
        out.append(np.mean([parts(pred[k],y,f["s1_pad_m"],f["s1_p04_pad_m"]) for k in keys],axis=0))
    return np.stack(out)

def summarize(x):
    n=len(x)
    assert x.shape==(n,5) and n>1
    avg=x.mean(axis=0)
    pen=x[:,1]+x[:,2]
    total=float(pen.sum())
    loo=(x[:,4].sum()-x[:,4])/(n-1)
    return dict(n_windows=n,width_change_m=float(avg[0]),
                added_penalty_already_missed_m=float(avg[1]),added_penalty_new_miss_m=float(avg[2]),
                coverage_drop_pp=float(100*avg[3]),score_change_m=float(avg[4]),
                windows_with_any_new_coverage_loss=int(np.sum(x[:,3]>0)),
                windows_with_any_added_penalty=int(np.sum(pen>0)),
                windows_with_positive_score_change=int(np.sum(x[:,4]>0)),
                top_1_window_penalty_share=float(np.max(pen)/total) if total else None,
                top_4_windows_penalty_share=float(sum(sorted(pen)[-4:])/total) if total else None,
                leave_one_window_out_change_min_m=float(loo.min()),
                leave_one_window_out_change_max_m=float(loo.max()),
                leave_one_window_out_rank_reversals=int(np.sum(np.sign(loo)!=np.sign(avg[4]))))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("s3","campus","vienna","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    inputs,sc,cc=panels(a.s3,a.campus,a.download)
    prior=old_cells()
    cal=R/"F47_three_block_calibration.json"
    assert digest(cal)==F47_SHA
    pads={(c["seed"],c["architecture"],c["recipe"]):c for c in read(cal)["results"]}
    ext={}
    assert preflight(a.vienna,ext)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    vs=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={n:windows(setup(a.vienna,n),vs[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plan={"continuous_only":training(src),"three_arm":fit_inputs(src,ext)}
    grouped=defaultdict(list)
    nverified=0
    hashes=[]
    for seed in SEEDS:
        for arch in ("transformer","bigru"):
            for rec,fit in plan.items():
                f=pads[seed,arch,rec]
                m=model_fit(arch,"full",seed,*fit)
                assert state_digest(m)==f["state_sha256"]
                hashes.append(f["state_sha256"])
                for name,rows in inputs.items():
                    pred=batch_predict(m,rows,"full")
                    scores={k:score(pred,f[v]) for k,v in PADS.items()}
                    for side,sign in SIGNS.items():
                        for arm in ARMS:
                            x=components(pred,f,sign,arm)
                            for k,z in scores.items():
                                ref=prior[name,seed,arch,rec,side,arm]
                                expected=[float(ref[f"{k}_{metric}"]) for metric in METRICS]
                                np.testing.assert_allclose(z[side][arm],expected,rtol=0,atol=1e-8)
                                nverified+=1
                            assert abs(x[:,4].mean()-(scores["s1_p04"][side][arm][3]-scores["s1"][side][arm][3]))<1e-10
                            grouped[name,rec,side,arm].append(x)
                print("matched frozen model and historical score cells",seed,arch,rec,flush=True)
    assert nverified==288 and len(hashes)==12
    aggregate={}
    for (name,rec,side,arm),xx in grouped.items():
        assert len(xx)==6
        aggregate.setdefault(name,{}).setdefault(rec,{}).setdefault("by_sign_arm",{}).setdefault(side,{})[arm]=summarize(np.mean(xx,axis=0))
    for name,rr in aggregate.items():
        for rec,val in rr.items():
            xx=[x for s in SIGNS for arm in ARMS for x in grouped[name,rec,s,arm]]
            assert len(xx)==24
            val["pooled_within_walk"]=summarize(np.mean(xx,axis=0))
    obj=dict(aggregation="Mean offsets within window/arm/sign; then equal window, fit, sign and arm weights. Leave-one-window-out is influence, not new inference.",
             model_hashes=hashes,prior_pad_group_cells_verified=nverified,s3_members=sc,campus_set_members=cc,by_walk=aggregate)
    (a.out/"F53_interval_tail.json").write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
