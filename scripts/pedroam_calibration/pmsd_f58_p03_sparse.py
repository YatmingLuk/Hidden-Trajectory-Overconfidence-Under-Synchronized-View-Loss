"""S5 exact same-budget sparse comparator on the frozen F49 P03 windows."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import zipfile

import numpy as np
import torch
from pmsd.design import Grid, paired_score
from pmsd.tampere import NS, brackets, xy
from scripts.pedroam_calibration.pmsd_f47_calibration_only import data_windows
from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import BASE, digest, read
from scripts.pedroam_calibration.pmsd_f57_p03_reveal import P03_SHA
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_pedroam_calibration_support import phone, ref
from scripts.pmsd_real_neural_pilot import padded, score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import device_panel
from scripts.pmsd_tampere_sparse_arm import build
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

R=BASE/"results/pedroam_calibration"
SEED_LABEL=("PedROAM-0421-PM-2026","P03")
DRAW_INDEX=0
PADS={"s1":"s1_pad_m","s1_p04":"s1_p04_pad_m"}
METRICS=("coverage","width_m","median_mae_m","interval_score_m")

def prepare(path,archived,*,draw_index=DRAW_INDEX):
    assert digest(path)==P03_SHA
    clock=read(R/"F49_P03_clock.json")
    assert clock["participant_code"]=="P03" and clock["unique_same_rounded_gps_coordinate_count"]==7140
    assert clock["unfiltered_cross_app_time_differences"]["absolute_ms_p95_max"][-1]<=2
    members=archived["members"]
    original=data_windows(path,"P03",members,31)
    gn,=[k for k in members if "/gnsslogger/" in k]
    motion,=[k for k in members if "/sensorlogger/" in k]
    refpath,=[k for k in members if k.startswith("reference/P03/")]
    with zipfile.ZipFile(path) as z:
        g,raw,a,acc,_=phone(z,gn,motion)
        rt,rm,_=ref(z,refpath)
    pe,rp=(xy(x,rm[0]) for x in (raw,rm))
    dev=(g,pe,a,acc,0.)
    lo=max(g[0],a[0],rt[0]);hi=min(g[-1],a[-1],rt[-1])
    n=0
    results=[]
    missing=Counter()
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        mid=s+12*NS
        grid=Grid(s,s+24*NS,NS)
        q=brackets(rt,mid,1_250_000_000)
        if q is None:
            continue
        i,j=q
        yy=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((mid-rt[i])/(rt[j]-rt[i]))
        pn,_=device_panel(dev,grid,yy)
        if pn is None:
            continue
        k=[x for x in pn[2] if -x in pn[2]]
        if not k:
            continue
        old,y=original[n]
        assert list(old)==[0,*k] and pn[-1]==y
        result,why=build(grid,pn,*SEED_LABEL,draw_index=draw_index)
        if result is None:
            missing[why]+=1
        else:
            base,alt,y_alt,legal=result
            assert np.array_equal(old[0],base) and y_alt==y and legal>0
            results.append((n,alt,y,legal))
        n+=1
    assert n==len(original)==len(results)+sum(missing.values())==31
    return original,results,dict(attempted=n,eligible=len(results),missing=dict(missing),
        legal_masks_min_max=[min(z[-1] for z in results),max(z[-1] for z in results)] if results else None,
        fixed_rank_policy={"namespace":"S5-public-r1","walk":SEED_LABEL[0],
                           "device":SEED_LABEL[1],"draw_index":draw_index,"per_window_key":"grid.start_ns"})

def compare(before,after,valid,p):
    z=[]
    for (a,y),(idx,_,yy,_) in zip(after,valid,strict=True):
        old,y0=before[idx]
        assert y==yy==y0 and all(a[k]==old[k] for k in a if k!=0)
        z.append([paired_score(padded(old[0],p),y),paired_score(padded(a[0],p),y)])
    zz=np.asarray(z)
    left,right=zz.mean(0)
    return {"sync":left.tolist(),"sparse":right.tolist(),"sparse_minus_sync":(right-left).tolist(),
            "window_median_error_improved":int((zz[:,1,2]-zz[:,0,2]<-1e-6).sum()),
            "window_median_error_worsened":int((zz[:,1,2]-zz[:,0,2]>1e-6).sum())}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("archive","vienna","out"):
        p.add_argument("--"+k,type=Path,required=True)
    q=p.parse_args()
    q.out.mkdir(parents=True,exist_ok=True)
    original,valid,support=prepare(q.archive,read(R/"F49_P03_support.json"))
    print(support,flush=True)
    (q.out/"F58_support.json").write_text(json.dumps(support,indent=2)+"\n")
    # Unavailable sparse inputs do not remove or change any F49 pairs.
    pad=R/"F47_three_block_calibration.json"
    assert digest(pad)==F47_SHA
    with (R/"F49_P03_grouped_scores.csv").open(newline="") as f:
        anchors={(int(r["seed"]),r["architecture"],r["recipe"],r["sign"],r["arm"]):r for r in csv.DictReader(f)}
    assert len(anchors)==48
    extra={}
    assert preflight(q.vienna,extra)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    old=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={n:windows(setup(q.vienna,n),old[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={"continuous_only":training(src),"three_arm":fit_inputs(src,extra)}
    rows=[]
    nverify=0
    for f in read(pad)["results"]:
        seed,arch,recipe=(f["seed"],f["architecture"],f["recipe"])
        m=model_fit(arch,"full",seed,*plans[recipe])
        assert state_digest(m)==f["state_sha256"]
        before=batch_predict(m,original,"full")
        for tag,k in PADS.items():
            sc=score(before,f[k])
            for sign in ("earlier","later"):
                for arm in ("sync","shifted"):
                    row=anchors[seed,arch,recipe,sign,arm]
                    assert int(row["windows"])==len(original)
                    np.testing.assert_allclose(sc[sign][arm],[float(row[f"{tag}_{x}"]) for x in METRICS],rtol=0,atol=1e-8)
                    nverify+=1
        if valid:
            after=batch_predict(m,[({**original[i][0],0:x},y) for i,x,y,_ in valid],"full")
            val={tag:compare(before,after,valid,f[k]) for tag,k in PADS.items()}
            assert val["s1"]["sparse_minus_sync"][2]==val["s1_p04"]["sparse_minus_sync"][2]
            rows.append(dict(seed=seed,architecture=arch,recipe=recipe,**val))
        print("verified frozen state and both F49 comparators",seed,arch,recipe,flush=True)
    assert nverify==96
    if valid:
        assert len(rows)==12
    grouped=defaultdict(list)
    for r in rows:
        grouped[r["recipe"]].append(r)
    summary={}
    for rec,rs in grouped.items():
        assert len(rs)==6
        bypad={}
        for tag in PADS:
            v=[r[tag] for r in rs]
            bypad[tag]=dict(fit_means=len(v),fit_means_improving_median_error=sum(x["sparse_minus_sync"][2]<-1e-6 for x in v),
                fit_means_worsening_median_error=sum(x["sparse_minus_sync"][2]>1e-6 for x in v),
                n_repeated_window_fit_pairs=len(v)*len(valid),
                improved_window_fit_pairs=sum(x["window_median_error_improved"] for x in v),
                worsened_window_fit_pairs=sum(x["window_median_error_worsened"] for x in v),
                **{field:dict(zip(METRICS,np.mean([x[field] for x in v],axis=0).tolist(),strict=True))
                   for field in ("sync","sparse","sparse_minus_sync")})
        summary[rec]=bypad
    out=dict(archive_sha256=P03_SHA,baseline_padded_groups_verified=nverify,support=support,
             summary_by_recipe=summary,fit_aggregates=rows)
    (q.out/"F58_p03_sparse.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
