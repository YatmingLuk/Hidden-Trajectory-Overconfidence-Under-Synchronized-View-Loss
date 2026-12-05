"""IdeaSpark S6 endpoint kNN: outcome-free k lock then held-out scoring."""
import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
from statistics import mean
import zipfile

import numpy as np

from pmsd.decision_kernel import EndpointKNN
from pmsd.design import Grid, block, offsets, paired_score
from pmsd.tampere import brackets, xy
from scripts.pedroam_calibration.pmsd_f61_point_endpoint import ARCHIVE, BASE, P03_SHA, R, README, read, sha
from scripts.pmsd_pedroam_calibration_support import phone, ref
from scripts.pmsd_real_neural_pilot import windows
from scripts.pmsd_tampere_shared_support import device_panel
from scripts.uliss_external_score import cohorts, prepare
from scripts.uliss_moving_score import moving_align
from scripts.vienna_score import EXPECTED, NS, cells, members, nearest, setup, target

METRICS=("coverage","width_m","median_mae_m","interval_score_m")
DURATION=24
# Desired order statistics are ceil(k*.05) and ceil(k*.95).
# Pick the smallest k with both strictly inside [1,k]. No validation or test outcome selects k.
K=next(k for k in range(3,101) if (k+19)//20>1 and (19*k+19)//20<k)
assert K==21


def endpoint_rows(d, expected, prefix):
    old=windows(d,expected)
    g,a,r,pe,re,acc,eligible,dual,_,_=d
    out=[]
    for st in sorted(eligible):
        i,j=(nearest(g,int(t)) for t in (st,st+DURATION*NS))
        if i is None or j is None:
            continue
        chord=pe[j]-pe[i]
        c=float(np.linalg.norm(chord))
        if c<2:
            continue
        grid=Grid(st,st+DURATION*NS,NS)
        b=cells(a,acc,grid)
        sh=offsets(grid,block(grid,10),{k:[()]*len(v) for k,v in b.items()})
        ks=[k for k in sorted(sh) if -k in sh]
        if not ks:
            continue
        xs,y=old[len(out)]
        assert st in dual and list(xs)==[0,*ks]
        yy=target(r,re,st+12*NS,pe[i],chord/c)
        assert abs(y-(yy-c/2))<1e-10
        out.append((f"{prefix}/{len(out):04}",c,DURATION,float(yy)))
    assert len(out)==len(old)
    return out


def source(path):
    checks=read(BASE/"results/round16_vienna_score.json")["extraction"]["member_checks"]
    assert read(path/"r16_manifest.json")["member_checks"]==checks
    for entry in checks:
        assert sha(path/entry["path"])==entry["sha256"]
    dat=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    groups={}
    for n in EXPECTED:
        d=setup(path,n)
        assert d[-1]["pass"]
        key=members(n)[0].split("/")[1]
        assert key not in groups
        groups[key]=endpoint_rows(d,dat[n],key)
    rows=[v for d in groups.values() for v in d]
    assert len(rows)==28 and len(groups)==3
    model=EndpointKNN.fit(rows,K)
    assert model.sd[0]>0 and model.sd[1]==0
    meta=dict(k=K,quantile_order_statistics=[(K+19)//20,(K+1)//2,(19*K+19)//20],
              selection="Smallest k whose empirical 5th and 95th percentile ranks are not extrema. No fitted validation loss or holdout target used.",
              training_member_manifest_sha256=sha(path/"r16_manifest.json"), source_windows=len(rows),
              source_windows_by_date={d:len(v) for d,v in groups.items()},
              fixed_duration_s=DURATION,active_features=["endpoint_chord_length_m"],
              model_payload_sha256=sha256(json.dumps(model.__dict__,sort_keys=True).encode()).hexdigest())
    return meta,model


def p03_rows(path):
    assert sha(path)==P03_SHA
    prior=read(R/"F49_P03_support.json")
    clock=read(R/"F49_P03_clock.json")
    assert prior["participant_code"]==clock["participant_code"]=="P03"
    assert clock["unfiltered_cross_app_time_differences"]["absolute_ms_p95_max"][-1]<=2
    files=prior["members"]
    gn,=[k for k in files if "/gnsslogger/" in k]
    mo,=[k for k in files if "/sensorlogger/" in k]
    gt,=[k for k in files if k.startswith("reference/P03/")]
    with zipfile.ZipFile(path) as z:
        for name,check in files.items():
            assert z.getinfo(name).file_size==check["bytes"]
            with z.open(name) as s:
                assert file_digest(s,"sha256").hexdigest()==check["sha256"]
        g,raw,a,acc,_=phone(z,gn,mo)
        rt,rm,_=ref(z,gt)
    pp,rr=xy(raw,rm[0]),xy(rm,rm[0])
    panel=g,pp,a,acc,0.
    out=[]
    lo=max(g[0],a[0],rt[0]);hi=min(g[-1],a[-1],rt[-1])
    for st in range((int(lo)//NS+31)*NS,int(hi)-DURATION*NS+1,DURATION*NS):
        mid=st+12*NS
        b=brackets(rt,mid,1_250_000_000)
        if b is None:
            continue
        i,j=b
        rm=rr[i] if i==j else rr[i]+(rr[j]-rr[i])*((mid-rt[i])/(rt[j]-rt[i]))
        grid=Grid(st,st+DURATION*NS,NS)
        z,_=device_panel(panel,grid,rm)
        if z is None or not any(-k in z[2] for k in z[2]):
            continue
        i,j=(nearest(g,int(t)) for t in (st,grid.end_ns))
        c=float(np.linalg.norm(pp[j]-pp[i]))
        y=float((rm-pp[i])@((pp[j]-pp[i])/c))
        assert abs(z[-1]-(y-c/2))<1e-10
        out.append((f"P03/{len(out):04}",c,DURATION,y))
    assert len(out)==31
    return out


def test(args,model):
    assert sha(args.archive)==ARCHIVE and sha(args.readme)==README
    cohorts_doc=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    pp={"P03":p03_rows(args.p03)}
    uu={}
    for n in (4,5,6):
        subject,key=cohorts(n)
        assert subject=="S2"
        kw=dict(align=moving_align,guard_early=True) if n!=6 else {}
        frame,d=prepare(args.uliss,n,**kw)
        assert frame["gate"]=="pass"
        expected=cohorts_doc["uliss_r17" if n==6 else "uliss_r18"]["archived_support"][key]
        uu[key]=endpoint_rows(d,expected,key)
    assert {x:len(z) for x,z in uu.items()}=={"TEST_04":7,"TEST_05":7,"TEST_06":12}
    pp.update(uu)
    pp["ULISS_S2"]=sum(uu.values(),[])
    old=read(R/"F61_point_endpoint.json")["panels"]
    prior=read(R/"F67_endpoint_interval.json")["panels"]
    res={}
    for name,z in pp.items():
        assert len(z)==old[name]["windows"]
        assert abs(mean(abs(y-c/2) for _,c,_,y in z)-old[name]["endpoint_mae_m"])<1e-10
        ss=[]
        for _,c,t,y in z:
            # Every mask sees the exact same pair of endpoint features.
            q=model.predict(c,t,alpha=.10)
            assert q==model.predict(c,t,alpha=.10) and q==model.predict(c,2*t,alpha=.10)
            ss.append(paired_score(q,y))
        v=dict(windows=len(z),knn=dict(zip(METRICS,map(float,np.asarray(ss).mean(axis=0)))))
        if name in prior:
            v["f67_same_support"]=prior[name]["probabilistic"]
        res[name]=v
    return res


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["freeze","score"])
    for k in ("vienna","out"):
        p.add_argument("--"+k,type=Path,required=True)
    for k in ("lock","p03","uliss","archive","readme"):
        p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    meta,m=source(a.vienna)
    if a.phase=="freeze":
        assert all(getattr(a,k) is None for k in ("lock","p03","uliss","archive","readme"))
        result=meta
    else:
        assert read(a.lock)==meta
        result=dict(lock_sha256=sha(a.lock), k=K, protocol="Point and probability comparison on the same archived windows. kNN has no calibration pad and cannot respond to the masks.",
                    heldout_sha256={"p03":P03_SHA,"uliss":ARCHIVE,"uliss_readme":README},
                    predecessor_sha256={p:sha(R/p) for p in ("F61_point_endpoint.json","F67_endpoint_interval.json")},
                    panels=test(a,m))
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
