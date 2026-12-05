"""S8 reference flank reveal on the locked F49 P03 holdout, with native reference UTC."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from pmsd.design import Grid
from pmsd.reveal import ReferenceRecord, make_reveal
from pmsd.tampere import NS, brackets, xy
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import BASE, digest, read
from scripts.pmsd_pedroam_calibration_support import phone, ref, nearest
from scripts.pmsd_tampere_shared_support import device_panel

R=BASE/"results/pedroam_calibration"
P03_SHA="6ed2e413e4a76ee669e6d96754c0f2562a37ca7a2d0ea584d8defd81df044915"
# Printed source UTC has three to six decimals. Guard the coarsest displayed increment.
UTC_GUARD_NS=1_000_000

def ns(x):
    return int(Decimal(x)*NS)

def read_matches(z,path):
    accepted={}
    counts=Counter()
    with z.open(path) as f:
        for row in csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig")):
            method=row["match_method"]
            counts[f"all_{method}"]+=1
            if row["gt_valid"].lower() not in ("true","1","1.0"):
                continue
            assert method=="nearest"
            matched=ns(row["observation_utc_seconds"])
            gt=ns(row["nearest_gt_utc_seconds"])
            assert abs((matched-gt)-ns(row["nearest_time_difference_s"]))<=1
            assert matched not in accepted
            accepted[matched]=(gt,int(row["epoch_id"]))
            counts["valid_nearest"]+=1
    assert len({v[0] for v in accepted.values()})==len(accepted)
    return accepted,counts

def select_all(path,original):
    assert digest(path)==P03_SHA
    archived=read(R/"F49_P03_support.json")
    clock=read(R/"F49_P03_clock.json")
    assert archived["participant_code"]==clock["participant_code"]=="P03"
    assert clock["unique_same_rounded_gps_coordinate_count"]==7140
    assert clock["unfiltered_cross_app_time_differences"]["absolute_ms_p95_max"][1]<=2
    frozen=archived["members"]
    gn,=[k for k in frozen if "/gnsslogger/" in k]
    motion,=[k for k in frozen if "/sensorlogger/" in k]
    refpath,=[k for k in frozen if k.startswith("reference/P03/")]
    with zipfile.ZipFile(path) as z:
        g,lat,a,acc,_=phone(z,gn,motion)
        rt,rm,meta=ref(z,refpath)
        matched,counts=read_matches(z,refpath)
    assert set(matched)==set(rt)
    assert counts["valid_nearest"]==meta["gt_valid_count"]==3576
    assert all(rt[k]<rt[k+1] for k in range(len(rt)-1))
    gt=np.array([matched[t][0] for t in rt],dtype=np.int64)
    assert np.all(np.diff(gt)>0)
    pe=xy(lat,rm[0]); rp=xy(rm,rm[0])
    dev=(g,pe,a,acc,0.)
    lo=max(g[0],a[0],rt[0]);hi=min(g[-1],a[-1],rt[-1])
    k=0; selected=[]
    miss=Counter()
    timing_changed_sources=0
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        mid=s+12*NS; grid=Grid(s,s+24*NS,NS)
        br=brackets(rt,mid,1_250_000_000)
        if br is None:
            continue
        i,j=br
        r=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((mid-rt[i])/(rt[j]-rt[i]))
        z,_=device_panel(dev,grid,r)
        if z is None:
            continue
        A,B,sh,W,u,y=z
        mirrored=[h for h in sh if -h in sh]
        if not mirrored:
            continue
        xx,y0=original[k]
        assert list(xx)==[0,*mirrored] and y0==y
        i0,i1=[nearest(g,t) for t in (s,grid.end_ns)]
        chord=pe[i1]-pe[i0]
        length=float(np.linalg.norm(chord))
        refs=[]
        exclude={int(gt[i]),int(gt[j])}
        for rr in range(np.searchsorted(gt,s),np.searchsorted(gt,grid.end_ns)):
            t=int(gt[rr])
            cell=grid.index(t)
            if (cell==grid.q or cell not in W or t in exclude or
                grid.index(t-UTC_GUARD_NS)!=cell or grid.index(t+UTC_GUARD_NS)!=cell):
                continue
            v=float((rp[rr]-pe[i0])@u-(t-s)/(24*NS)*length)
            refs.append(ReferenceRecord(t,matched[rt[rr]][1],(v,),True))
        ap={j:[(float(x),) for x in A[j]] for j in grid.domain}
        bp={j:[] if not len(B[j]) else [(float(np.std(np.linalg.norm(B[j],axis=1))),)] for j in grid.domain}
        base,alt,cells=make_reveal(grid,ap,bp,W,mid,refs,1,1)
        assert np.array_equal(np.asarray(base)[:,:4],xx[0])
        if alt is None:
            have={-1 if grid.index(r.timestamp)<grid.q else 1 for r in refs}
            miss["both" if not have else "earlier" if -1 not in have else "later"]+=1
        else:
            alt=np.asarray(alt)[:,:4]
            qrow=grid.domain.index(grid.q)
            assert np.array_equal(alt[qrow],xx[0][qrow]) and not np.any(alt[qrow,[2,3]])
            assert np.array_equal(alt[:,[1,3]],xx[0][:,[1,3]])
            assert set(np.flatnonzero(np.any(xx[0]!=alt,axis=1)))=={grid.domain.index(j) for j in cells}
            lm,rm_=[min((r for r in refs if grid.index(r.timestamp)==j),key=lambda r:(abs(r.timestamp-mid),r.annotation_rank))
                    for j in cells]
            assert lm.timestamp<mid<rm_.timestamp and not {lm.timestamp,rm_.timestamp}&exclude
            ix={v.annotation_rank for v in (lm,rm_)}
            timing_changed_sources+=sum(grid.index(int(t0))!=grid.index(actual) for t0,(actual,rank) in matched.items() if rank in ix)
            interp=lm.value[0]+(rm_.value[0]-lm.value[0])*(mid-lm.timestamp)/(rm_.timestamp-lm.timestamp)
            selected.append((k,alt,y,interp,[(mid-lm.timestamp)/NS,(rm_.timestamp-mid)/NS]))
        k+=1
    assert len(original)==k==len(selected)+sum(miss.values())==31
    return selected,dict(attempted=k,supported=len(selected),missing=dict(miss),source_counts=dict(counts),
                         selected_sources_assigned_to_different_cell_with_native_utc=timing_changed_sources,
                         max_abs_nearest_timestamp_adjustment_s=float(np.max(np.abs(gt-rt))/NS),
                         native_timestamp_boundary_guard_ns=UTC_GUARD_NS,
                         median_abs_seconds_to_midpoint=np.median([x[-1] for x in selected],axis=0).tolist() if selected else None,
                         same_reference_two_flank_linear_mae_m=float(np.mean([abs(x[2]-x[3]) for x in selected])) if selected else None)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("archive","vienna","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--support-only",action="store_true")
    q=p.parse_args()
    import torch
    from scripts.pedroam_calibration.pmsd_f47_calibration_only import data_windows
    from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA
    from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
    from scripts.pmsd_real_neural_pilot import score
    from scripts.pmsd_tampere_reference_reveal import stats
    from scripts.pmsd_tampere_sequence_replay import state_digest
    from scripts.pmsd_three_arm_fit import fit_inputs
    from scripts.pmsd_vienna_sparse_fit_support import preflight
    assert digest(q.archive)==P03_SHA
    original=data_windows(q.archive,"P03",read(R/"F49_P03_support.json")["members"],31)
    added,support=select_all(q.archive,original)
    q.out.mkdir(parents=True,exist_ok=True)
    (q.out/"F57_support.json").write_text(json.dumps(support,indent=2,allow_nan=False)+"\n")
    print(support,flush=True)
    if q.support_only or not added:
        return
    pad=R/"F47_three_block_calibration.json"
    assert digest(pad)==F47_SHA
    with (R/"F49_P03_grouped_scores.csv").open(newline="") as f:
        anchors={(int(r["seed"]),r["architecture"],r["recipe"],r["sign"],r["arm"]):r for r in csv.DictReader(f)}
    assert len(anchors)==48
    ex={}
    assert preflight(q.vienna,ex)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    frozen=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={n:windows(setup(q.vienna,n),frozen[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={"continuous_only":training(src),"three_arm":fit_inputs(src,ex)}
    results=[]
    nverify=0
    grouped=defaultdict(list)
    for h in read(pad)["results"]:
        seed,arch,recipe=(h["seed"],h["architecture"],h["recipe"])
        m=model_fit(arch,"full",seed,*plans[recipe])
        assert state_digest(m)==h["state_sha256"]
        before=batch_predict(m,original,"full")
        for tag,key in (("s1","s1_pad_m"),("s1_p04","s1_p04_pad_m")):
            sc=score(before,h[key])
            for sign in ("earlier","later"):
                for arm in ("sync","shifted"):
                    row=anchors[seed,arch,recipe,sign,arm]
                    assert int(row["windows"])==len(original)
                    np.testing.assert_allclose(sc[sign][arm],[float(row[f"{tag}_{c}"]) for c in ("coverage","width_m","median_mae_m","interval_score_m")],rtol=0,atol=1e-8)
                    nverify+=1
        after=batch_predict(m,[({**original[i][0],0:x},y) for i,x,y,*_ in added],"full")
        assert all(y==row[2] and all(p[k]==before[row[0]][0][k] for k in p if k!=0)
                   for (p,y),row in zip(after,added,strict=True))
        b=np.asarray([before[x[0]][0][0][1] for x in added])
        a=np.asarray([xs[0][1] for xs,y in after])
        r=dict(seed=seed,architecture=arch,recipe=recipe,**stats(b,a,np.asarray([x[2] for x in added])))
        results.append(r);grouped[recipe].append(r)
        print("verified frozen state and both F49 comparators",seed,arch,recipe,flush=True)
    assert nverify==96 and len(results)==12
    summary={}
    for rec,rr in grouped.items():
        d=[z["delta_mae_m"] for z in rr]
        assert len(d)==6
        summary[rec]=dict(mean_delta_mae_m=float(np.mean(d)),min_delta_mae_m=min(d),max_delta_mae_m=max(d),
                          fit_means_improved=sum(v< -1e-6 for v in d),
                          repeated_fit_window_pairs={k:sum(z[k] for z in rr) for k in ("improved","worsened","tied")})
    out=dict(archive_sha256=P03_SHA,baseline_padded_groups_verified=nverify,support=support,
             summary_by_recipe=summary,fit_aggregates=results)
    (q.out/"F57_p03_reveal.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
