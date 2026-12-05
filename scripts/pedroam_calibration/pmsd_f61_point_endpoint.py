"""Endpoint-only midpoint point predictions on the frozen P03 and ULISS S2 panels."""
import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path
from statistics import mean
import zipfile

import numpy as np
from pmsd.design import Grid, block, offsets
from pmsd.tampere import brackets, xy
from scripts.pmsd_pedroam_calibration_support import phone, ref
from scripts.pmsd_real_neural_pilot import ARCHIVE, README, take_uliss
from scripts.pmsd_tampere_shared_support import device_panel
from scripts.uliss_external_score import cohorts, prepare
from scripts.uliss_moving_score import moving_align
from scripts.vienna_score import cells, nearest, target, NS

BASE=Path(__file__).resolve().parents[2]
R=BASE/"results/pedroam_calibration"
P03_SHA="6ed2e413e4a76ee669e6d96754c0f2562a37ca7a2d0ea584d8defd81df044915"
RECIPES=("continuous_only","three_arm")

def read(p):
    return json.loads(Path(p).read_text())

def sha(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()

def linear_error(p0,p1,rtarget):
    chord=p1-p0
    assert np.linalg.norm(chord)>=2
    return abs(float((rtarget-(p0+p1)*0.5)@(chord/np.linalg.norm(chord))))

def p03(path):
    assert sha(path)==P03_SHA
    prior=read(R/"F49_P03_support.json")
    clocks=read(R/"F49_P03_clock.json")
    assert prior["participant_code"]==clocks["participant_code"]=="P03"
    assert clocks["unfiltered_cross_app_time_differences"]["absolute_ms_p95_max"][-1]<=2
    files=prior["members"]
    gn,=[k for k in files if "/gnsslogger/" in k]
    motion,=[k for k in files if "/sensorlogger/" in k]
    gt,=[k for k in files if k.startswith("reference/P03/")]
    with zipfile.ZipFile(path) as z:
        for k,v in files.items():
            assert z.getinfo(k).file_size==v["bytes"]
            with z.open(k) as f:
                assert file_digest(f,"sha256").hexdigest()==v["sha256"]
        g,raw,a,acc,_=phone(z,gn,motion)
        rt,rm,_=ref(z,gt)
    p,r=(xy(x,rm[0]) for x in (raw,rm))
    d=(g,p,a,acc,0.)
    lo=max(g[0],a[0],rt[0]); hi=min(g[-1],a[-1],rt[-1])
    err=[]; signed=0
    for t in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        mid=t+12*NS
        br=brackets(rt,mid,1_250_000_000)
        if br is None:
            continue
        i,j=br
        y=r[i] if i==j else r[i]+(r[j]-r[i])*((mid-rt[i])/(rt[j]-rt[i]))
        grid=Grid(t,t+24*NS,NS)
        z,_=device_panel(d,grid,y)
        if z is None:
            continue
        ss=[k for k in z[2] if -k in z[2]]
        if not ss:
            continue
        i,j=[nearest(g,t0) for t0 in (t,grid.end_ns)]
        alt=linear_error(p[i],p[j],y)
        assert abs(alt-abs(z[-1]))<1e-10
        err.append(alt)
        signed+=len(ss)
    assert len(err)==prior["technical_screen"]["exact_support"]["mirrored_magnitude"]==31
    return dict(windows=len(err),signed_offsets=signed,endpoint_mae_m=mean(err))

def uliss(root,arc,rd):
    assert sha(arc)==ARCHIVE and sha(rd)==README
    expected=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    old=take_uliss(root,(4,5,6),expected,"S2")
    out={}
    for n in (4,5,6):
        person,k=cohorts(n)
        assert person=="S2"
        kw=dict(align=moving_align,guard_early=True) if n!=6 else {}
        frame,d=prepare(root,n,**kw)
        assert frame["gate"]=="pass"
        gg,aa,rt,pp,refp,acc,eligible,dual,_,_=d
        err=[]; signed=0
        for t in sorted(eligible):
            i,j=(nearest(gg,int(x)) for x in (t,t+24*NS))
            if i is None or j is None:
                continue
            chord=pp[j]-pp[i]
            width=np.linalg.norm(chord)
            if width<2:
                continue
            grid=Grid(t,t+24*NS,NS)
            B=cells(aa,acc,grid);W=block(grid,10)
            sh=offsets(grid,W,{h:[()]*len(v) for h,v in B.items()})
            kk=[h for h in sorted(sh) if -h in sh]
            if not kk:
                continue
            mid=t+12*NS
            prev,y=old[k][len(err)]
            assert list(prev)==[0,*kk] and t in dual
            u=chord/width
            forward=target(rt,refp,mid,pp[i],u)
            backward=target(rt,refp,mid,pp[j],-u)
            assert abs(forward+backward-width)<1e-10
            score_f=abs(forward-width*.5)
            score_b=abs(backward-width*.5)
            assert abs(score_f-score_b)<1e-10 and abs(score_f-abs(y))<1e-10
            err.append(score_f)
            signed+=len(kk)
        assert len(err)==len(old[k])
        out[k]=dict(windows=len(err),signed_offsets=signed,endpoint_mae_m=mean(err))
    total=sum(r["windows"] for r in out.values())
    assert total==26
    pooled=dict(windows=total,signed_offsets=sum(r["signed_offsets"] for r in out.values()),
                endpoint_mae_m=sum(r["windows"]*r["endpoint_mae_m"] for r in out.values())/total)
    return {**out,"ULISS_S2":pooled}

def median_rows(path,panel_key):
    out={}
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            if r["arm"]=="sync" and (panel_key is None or r["panel"]==panel_key):
                ns=(int(r["seed"]),r["architecture"],r["recipe"])
                n=int(r["windows"] if panel_key is None else r["test_windows"])
                suffix="median_mae_m" if panel_key is None else "predictive_median_mae_m"
                val=float(r["s1_"+suffix])
                assert val==float(r["s1_p04_"+suffix])
                if ns in out:
                    assert out[ns]==(n,val)
                out[ns]=n,val
    assert len(out)==12
    return out

def attach_neural(groups):
    p03=read(R/"F59_p03_sparse_sensitivity.json")
    ul=read(R/"F60_uliss_s2_sparse.json")
    assert p03["draw0_matches_f58_fit_aggregates"] and ul["verified_F48_padded_cells"]==96
    f49=median_rows(R/"F49_P03_grouped_scores.csv",None)
    f48=median_rows(R/"F48_grouped_holdout_scores.csv","ULISS_S2")
    for g,x in groups.items():
        v={}
        for recipe in RECIPES:
            if g=="P03":
                r=p03["summary_by_recipe_draw"][recipe]
                prior=f49
                mk="median_mae_m"
            else:
                r=ul["grouped"]["all" if g=="ULISS_S2" else g][recipe]
                prior=f48 if g=="ULISS_S2" else None
                mk="predictive_median_mae_m"
            assert list(map(int,r))==list(range(5))
            assert all(o["windows"]==x["windows"] for o in r.values())
            sync=r["0"]["s1"]["sync"][mk]
            assert all(z["s1"]["sync"][mk]==z["s1_p04"]["sync"][mk]==sync for z in r.values())
            if prior is not None:
                group=[v for k,v in prior.items() if k[2]==recipe]
                assert len(group)==6 and all(n==x["windows"] for n,_ in group)
                assert abs(mean(z for _,z in group)-sync)<1e-9
            sparse=mean(o["s1"]["sparse"][mk] for o in r.values())
            v[recipe]=dict(neural_synchronized_mae_m=sync,neural_sparse_mean_across_five_ranks_m=sparse,
                      sync_minus_endpoint_m=sync-x["endpoint_mae_m"],sparse_minus_endpoint_m=sparse-x["endpoint_mae_m"])
        x["published_same_support"]=v

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("p03","uliss","archive","readme","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    groups={"P03":p03(a.p03),**uliss(a.uliss,a.archive,a.readme)}
    attach_neural(groups)
    result=dict(scope="Point interpolation only. No endpoint probability intervals or models fitted.",
        source_sha256={n:sha(R/n) for n in ("F49_P03_support.json","F49_P03_grouped_scores.csv",
                  "F48_grouped_holdout_scores.csv","F59_p03_sparse_sensitivity.json","F60_uliss_s2_sparse.json")},
        p03_archive_sha256=P03_SHA,uliss_archive_sha256=ARCHIVE,uliss_readme_sha256=README,
        panels=groups)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
