"""F56: S8 reference-flank positive control on the fixed F51/F52 campus windows."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import numpy as np
from pmsd.design import Grid
from pmsd.remote_zip import fetch_ranges
from pmsd.tampere import NS, brackets, reference, xy
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import (
    ARCHIVE_API, BASE, SIZE, MEMBERS as M51, digest, panel, read,
)
from scripts.pedroam_calibration.pmsd_f52_campus_holdouts import MEMBERS as M52
from scripts.pmsd_tampere_shared_support import actual_phone, device_panel

R=BASE/"results/pedroam_calibration"
PANELS={"pixel7":(M51["pixel7"],"F51",7),
        "samsung_a52":(M52["samsung_a52"],"F52",8),
        "oneplus_nord2":(M52["oneplus_nord2"],"F52",7)}

def source(root,download):
    checks={}
    for (phone,rover),tag,_ in PANELS.values():
        old=read(R/f"{tag}_support.json")["members"]
        for n in (phone,rover):
            checks[n]=old[n]
    assert len(checks)==6
    if download:
        found=fetch_ranges(ARCHIVE_API,SIZE,list(checks),root,max_bytes=90*1024**2)["member_checks"]
        assert {z["path"]:z for z in found}==checks
    assert all(digest(root/k)==v["sha256"] for k,v in checks.items())
    return checks

def collect(root,phone,rover,archived):
    from scripts.pmsd_tampere_reference_reveal import make_example
    r,pos,quality=reference(root/rover)
    dev=actual_phone(root/phone,pos[0])
    ref=xy(pos,pos[0])
    lo=max(r[0],dev[0][0],dev[2][0])
    hi=min(r[-1],dev[0][-1],dev[2][-1])
    k=0
    support=[]
    missing=Counter()
    for start in range((int(r[0])//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        if start<lo:
            continue
        t=start+12*NS
        pair=brackets(r,t,1_250_000_000)
        if pair is None:
            continue
        i,j=pair
        if not quality[i,0]==quality[j,0]==1:
            continue
        mid=ref[i] if i==j else ref[i]+(ref[j]-ref[i])*((t-r[i])/(r[j]-r[i]))
        grid=Grid(start,start+24*NS,NS)
        build,_=device_panel(dev,grid,mid)
        if build is None:
            continue
        kk=sorted(n for n in build[2] if -n in build[2])
        if not kk:
            continue
        old,y=archived[k]
        assert list(old)==[0,*kk] and y==build[-1]
        ex,why=make_example(grid,build,dev,r,ref,quality)
        if ex is None:
            missing[why]+=1
        else:
            base,new,y2,fallback,dist=ex
            assert np.array_equal(base,old[0]) and y2==y
            support.append((k,new,y,fallback,dist))
        k+=1
    assert k==len(archived)==len(support)+sum(missing.values())
    return support,dict(supported=len(support),attempted=k,missing=dict(missing),
        median_position_separation_s=np.median([z[-1] for z in support],axis=0).tolist() if support else None,
        same_rover_two_flank_linear_mae_m=float(np.mean([abs(z[3]-z[2]) for z in support])) if support else None)

def baseline_table():
    tbl={}
    for tag in ("F51","F52"):
        with (R/f"{tag}_grouped.csv").open(newline="") as f:
            for r in csv.DictReader(f):
                if r["panel"] in PANELS and r["arm"] in ("sync","shifted"):
                    key=(int(r["seed"]),r["architecture"],r["recipe"],r["panel"],r["sign"],r["arm"])
                    assert key not in tbl
                    tbl[key]=r
    assert len(tbl)==144
    return tbl

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("data","vienna","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    source_checks=source(a.data,a.download)
    import torch
    from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA, METRICS
    from scripts.pmsd_native_sequence_pilot import EXPECTED, SEEDS, batch_predict, model_fit, setup, training, windows
    from scripts.pmsd_real_neural_pilot import score
    from scripts.pmsd_tampere_reference_reveal import stats
    from scripts.pmsd_tampere_sequence_replay import state_digest
    from scripts.pmsd_three_arm_fit import fit_inputs
    from scripts.pmsd_vienna_sparse_fit_support import preflight
    orig,ext,counts={},{},{}
    for name,((phone,rover),tag,n) in PANELS.items():
        xx,ss=panel(a.data,phone,rover)
        assert len(xx)==n and ss==read(R/f"{tag}_support.json")["panels"][name]
        orig[name]=xx
        ext[name],counts[name]=collect(a.data,phone,rover,xx)
        print(name,counts[name],flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"F56_support.json").write_text(json.dumps(counts,indent=2,allow_nan=False)+"\n")
    frozen=R/"F47_three_block_calibration.json"
    assert digest(frozen)==F47_SHA
    cal={(r["seed"],r["architecture"],r["recipe"]):r for r in read(frozen)["results"]}
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    vs=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={n:windows(setup(a.vienna,n),vs[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    plan={"continuous_only":training(src),"three_arm":fit_inputs(src,sparse)}
    anchors=baseline_table()
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    fits=[]
    verified=0
    for seed in SEEDS:
        for arch in ("transformer","bigru"):
            for recipe,fit in plan.items():
                c=cal[seed,arch,recipe]
                model=model_fit(arch,"full",seed,*fit)
                assert state_digest(model)==c["state_sha256"]
                for name,xx in orig.items():
                    pred=batch_predict(model,xx,"full")
                    for pad,k in (("s1","s1_pad_m"),("s1_p04","s1_p04_pad_m"),("three_block","three_group_pad_m")):
                        z=score(pred,c[k])
                        for sign in ("earlier","later"):
                            for arm in ("sync","shifted"):
                                row=anchors[seed,arch,recipe,name,sign,arm]
                                assert len(xx)==int(row["paired_windows"])
                                np.testing.assert_allclose(z[sign][arm],[float(row[f"{pad}_{m}"]) for m in METRICS],rtol=0,atol=1e-8)
                                verified+=1
                    flanks=ext[name]
                    if not flanks:
                        continue
                    # Preserve the original batch dimensions; alter only the synchronized features.
                    after=batch_predict(model,[({**xx[i][0],0:x},y) for i,x,y,*_ in flanks],"full")
                    assert all(y==x[2] for (_,y),x in zip(after,flanks,strict=True))
                    assert all(all(v[k]==pred[i][0][k] for k in v if k!=0)
                               for (v,_),(i,*_) in zip(after,flanks,strict=True))
                    q0=np.asarray([pred[x[0]][0][0][1] for x in flanks])
                    q1=np.asarray([v[0][1] for v,y in after])
                    true=np.asarray([x[2] for x in flanks])
                    fits.append(dict(panel=name,seed=seed,architecture=arch,recipe=recipe,**stats(q0,q1,true)))
                print("verified",seed,arch,recipe,flush=True)
    assert verified==432
    combos=defaultdict(list)
    for row in fits:
        combos[row["panel"],row["recipe"]].append(row)
    summarized={}
    for (name,recipe),rows in combos.items():
        assert len(rows)==6
        du=[z["delta_mae_m"] for z in rows]
        summarized.setdefault(name,{})[recipe]=dict(
            fit_means=len(du),improved_fit_means=sum(x < -1e-6 for x in du),
            worsened_fit_means=sum(x > 1e-6 for x in du),
            mean_delta_mae_m=float(np.mean(du)),min_delta_mae_m=min(du),max_delta_mae_m=max(du),
            repeated_fit_window_pairs={k:sum(z[k] for z in rows) for k in ("improved","worsened","tied")})
    output=dict(baseline_padded_groups_verified=verified,member_sha256=source_checks,
                support=counts,summary_by_panel_recipe=summarized,fit_aggregates=fits)
    (a.out/"F56_campus_reveal.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
