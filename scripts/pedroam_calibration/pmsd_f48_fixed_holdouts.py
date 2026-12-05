"""F48: score the fixed old heldouts with three immutable calibration scales."""
import argparse, csv, hashlib, json
from collections import Counter
from pathlib import Path
import torch
from scripts.pmsd_native_sequence_pilot import (ARCHIVE,README,EXPECTED,SEEDS,
    batch_predict,model_fit,setup,sha,take_uliss,training,windows)
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_reference_reveal import read,require_members
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import S3,S4,audit
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

F47_SHA="00b662ac47055ef40be5042b600a5d358ba8bb4332624c1fce4d2466197e0546"
METRICS=("coverage_fraction","width_m","predictive_median_mae_m","interval_score_m")
SIDES={"earlier":-1,"later":1}
ARMS=("sync","shifted")

def parity(scores, anchors, key, panel, label):
    for side, z in scores.items():
        for arm in ARMS:
            prev=anchors[(*key,panel,side,arm)]
            for i,m in enumerate(METRICS):
                actual=z[arm][i]
                reference=float(prev[label+"_"+m])
                assert abs(actual-reference)<=1e-8, (key,panel,side,arm,label,m,actual,reference)

def crosses(preds, old, new, side, arm):
    # Count unique supported windows with at least one bound crossing.
    # Shifted comparisons still get their original fractional scoring weights.
    n=0; examples=0
    for z,y in preds:
        allowed=[k for k in z if k*side>0]
        assert allowed
        kk=[0] if arm=="sync" else allowed
        wins=sum((z[k][0]-new<=y<=z[k][2]+new)!=(z[k][0]-old<=y<=z[k][2]+old) for k in kk)
        n+=bool(wins)
        examples+=wins
    return n,examples

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    d=p.parse_args().data
    frozen=d/"F47_three_block_calibration.json"
    assert sha(frozen)==F47_SHA
    cal={(r["seed"],r["architecture"],r["recipe"]):r for r in read(frozen)["results"]}
    assert len(cal)==12
    assert sha(d/"uliss.7z")==ARCHIVE and sha(d/"uliss-readme.txt")==README
    info=read("results/pmsd_three_arm_fit.json")
    v=d/"vienna"; ext={}; assert preflight(v,ext)==info["source"]
    support=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    src={n:windows(setup(v,n),support["vienna_r16"]["archived_support"][n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    s2=take_uliss(d/"uliss-s2",(4,5,6),support,"S2")
    panels={"ULISS_S2":sum(s2.values(),[])}
    assert len(panels["ULISS_S2"])==26
    tr=read("results/pmsd_tampere_shared_support.json")
    require_members(d/"tampere","f11_manifest.json",tr["manifest"]["member_checks"])
    for s,n in ((S3,33),(S4,13)):
        fixed={}; assert audit(d/"tampere",s,collect_fixed=fixed)==tr["walks"][s]
        assert set(fixed)=={"pixel","oneplus"} and all(len(x)==n for x in fixed.values())
        assert all(list(x)==list(y) for (x,_),(y,_) in zip(fixed["pixel"],fixed["oneplus"],strict=True))
        panels.update({s+"/"+k:v for k,v in fixed.items()})
    anchors={}
    with (d/"f37_grouped.csv").open(newline="") as fp:
        for r in csv.DictReader(fp):
            k=(int(r["seed"]),r["architecture"],r["recipe"],r["test_panel"],r["paired_sign"],r["arm"])
            assert k not in anchors and len(panels[r["test_panel"]])==int(r["test_windows"])
            f=cal[k[:3]]
            assert abs(f["s1_pad_m"]-float(r["original_S1_pad_m"]))<=1e-12
            assert abs(f["s1_p04_pad_m"]-float(r["equal_block_extended_pad_m"]))<=1e-12
            anchors[k]=r
    assert len(anchors)==240
    torch.set_num_threads(2); torch.use_deterministic_algorithms(True)
    plan={"continuous_only":training(src),"three_arm":fit_inputs(src,ext)}
    preds={}
    prior={}
    for seed in SEEDS:
        for arch in ("transformer","bigru"):
            for recipe,fit in plan.items():
                k=(seed,arch,recipe)
                m=model_fit(arch,"full",seed,*fit)
                f=cal[k]; assert state_digest(m)==f["state_sha256"]
                for panel, inputs in panels.items():
                    batch=batch_predict(m,inputs,"full")
                    preds[k,panel]=batch
                    z0=score(batch,f["s1_pad_m"])
                    z1=score(batch,f["s1_p04_pad_m"])
                    parity(z0,anchors,k,panel,"old")
                    parity(z1,anchors,k,panel,"extended")
                    prior[k,panel]=(z0,z1)
                print("verified both prior baselines:",k,flush=True)
    rows=[]
    for (k,panel),batch in preds.items():
        f=cal[k]; old,duo,new=[f[n] for n in ("s1_pad_m","s1_p04_pad_m","three_group_pad_m")]
        z0,z1=prior[k,panel]; z2=score(batch,new)
        if old==new: assert z2==z0
        for side,sign in SIDES.items():
            for arm in ARMS:
                prev,p04,cur=[z[side][arm] for z in (z0,z1,z2)]
                assert prev[2]==p04[2]==cur[2],(k,panel,side,arm)
                assert abs((cur[1]-prev[1])-2*(new-old))<=1e-12
                from_s1, n0=crosses(batch,old,new,sign,arm)
                from_p04, n1=crosses(batch,duo,new,sign,arm)
                other="shifted" if arm=="sync" else "sync"
                rows.append({"seed":k[0],"architecture":k[1],"recipe":k[2],"panel":panel,"sign":side,"arm":arm,
                    "test_windows":len(batch),"paired_companion_arm":other,
                    **{f"{label}_{metric}":value for label,z in
                      zip(("s1","s1_p04","three_block","delta_vs_s1","delta_vs_s1_p04"),
                           (prev,p04,cur,[a-b for a,b in zip(cur,prev)],
                            [a-b for a,b in zip(cur,p04)])) for metric,value in zip(METRICS,z)},
                    **{label+"_sync_minus_shifted_"+metric:val for label,z in
                       zip(("s1","s1_p04","three_block"),(z0,z1,z2)) for
                       metric,val in zip(METRICS,z[side]["delta"])},
                    "windows_with_any_crossing_vs_s1":from_s1,"arm_predictions_crossing_vs_s1":n0,
                    "windows_with_any_crossing_vs_s1_p04":from_p04,"arm_predictions_crossing_vs_s1_p04":n1})
    assert len(rows)==240
    with (d/"F48_grouped_holdout_scores.csv").open("w",newline="") as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    print("completed 240 grouped outputs", flush=True)

if __name__=="__main__":
    main()
