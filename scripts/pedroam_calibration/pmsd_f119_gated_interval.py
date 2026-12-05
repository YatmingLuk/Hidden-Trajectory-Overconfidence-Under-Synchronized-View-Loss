"""F119 source-only midpoint interval gate; deliberately accepts no holdout input."""
import argparse, json, zipfile
from itertools import permutations
from pathlib import Path
import numpy as np
from pmsd.design import Grid
from pmsd.tampere import NS,xy
from scripts.vienna_score import features,members,setup
from scripts.pedroam_calibration.pmsd_f116_whole_walk import (
    GN,MOTION,REF,P04_SHA,Z,anchor_record,fit_all,q90,qrows,raw_features,raw_q,
    sha,subset,var)
from scripts.pedroam_calibration.pmsd_f118_paired_device_quality import previous
from scripts.pmsd_pedroam_calibration_support import phone,ref,text

VIENNA=("13","24","33")
SCORE_METHODS=("plain","geometry","raw","local","smooth",
               "range_switch","stable_switch","stable_split")
def table(ids,g,pg,q,r,rp,valid):
    rows=[]; hist=[]
    for ident in ids:
        s,i,j,a,w,_=ident
        x=anchor_record(ident,g,pg,q,r,rp,valid)
        assert x is not None
        olds=[previous(g,q,k,s) for k in a]
        # Hidden positions in the current window cannot determine the gate.
        test=q.copy()
        mask=(g>=s+w[0]*NS)&(g<s+(w[-1]+1)*NS)
        test[mask]=1e9
        assert np.array_equal(olds,[previous(g,test,k,s) for k in a],equal_nan=True)
        assert not any(mask[k] for k in a)
        rows.append(x);hist.append(olds)
    X=np.asarray(rows);H=np.asarray(hist)
    assert np.isfinite(X).all()
    assert (H[np.isfinite(H)]>0).all()
    return X,H

def load_sources(vienna,p04):
    m={x["path"]:x["sha256"] for x in json.loads((vienna/"r16_manifest.json").read_text())["member_checks"]}
    for path,h in m.items():assert sha(vienna/path)==h
    out={}
    for n in VIENNA:
        g,a,r,pe,rp,_,_,dual,_,f=setup(vienna,n);assert f["pass"]
        file=vienna/members(n)[2];g2,lla,_,_=features(file);assert np.array_equal(g,g2)
        q=raw_q(file,g2,lla);valid=np.ones(len(r),bool)
        ids,_=subset(g,pe,a,r,valid,q,lambda x:x,allowed=dual)
        out[n]=table(ids,g,pe,q,r,rp,valid)
    assert sha(p04)==P04_SHA
    with zipfile.ZipFile(p04) as z:
        g,ll,a,_,_=phone(z,GN,MOTION)
        with text(z,GN) as f:t,ll2,q=qrows(f)
        assert np.array_equal(t,g) and np.array_equal(ll,ll2)
        r,rr,_=ref(z,REF)
    assert np.isfinite(q).all() and (q>0).all()
    pe,rp=xy(ll,rr[0]),xy(rr,rr[0]);valid=np.ones(len(r),bool)
    ids,_=subset(g,pe,a,r,valid,q,lambda lo:(int(lo)//NS+31)*NS)
    out["P04"]=table(ids,g,pe,q,r,rp,valid)
    assert {z:len(h[0]) for z,h in out.items()}=={"13":5,"24":14,"33":9,"P04":12}
    return out,dict(vienna=m,p04_archive_sha=P04_SHA)

def decisions(X,H,low,hi):
    ranges=np.all((X[:,4:6]>=low)&(X[:,4:6]<=hi),axis=1)
    drift=np.all(np.isfinite(H)&(np.abs(X[:,4:6]-np.log(H))<=np.log(2)),axis=1)
    return ranges,ranges&drift

def old_scales(X,p):
    sg=np.sqrt(var(X,p["geometry"]));sq=np.sqrt(var(X,p["challenger"]))
    hi_gap=X[:,6]>=p["fit_gap_cut"];hi_q=X[:,4:6].mean(1)>=p["fit_quality_cut"]
    local=sg*np.array([p["local_q"][str(int(a))+str(int(b))] for a,b in zip(hi_gap,hi_q)])
    zx=np.c_[np.ones(len(X)),(raw_features(X)-p["smooth_center"])/p["smooth_scale"]]
    return dict(plain=Z*np.sqrt(var(X,[np.log(1.15),0])),
                geometry=sg*p["geometry_q"], raw=sq*p["challenger_q"],
                local=local,smooth=np.exp(zx@p["smooth_coef"])*p["smooth_q"]),sq

def metric(h,e,m=None):
    if m is not None: h=h[m];e=e[m]
    if not len(e):return None
    return dict(n=len(e),interval_score=float(np.mean(2*h+20*np.maximum(e-h,0))),
        coverage=float(np.mean(e<=h)),covered=int(np.sum(e<=h)),
        width=float(np.mean(2*h)),mae=float(np.mean(e)))
def eval_one(data,t,c,v):
    F,fh=data[t];C,ch=data[c];X,H=data[v]
    ep=np.abs(X[:,0]);ca=np.abs(C[:,0])
    p=fit_all([F],[C]);lo,hi=np.quantile(F[:,4:6],[.05,.95])
    rr,ss=decisions(X,H,lo,hi);cr,cs=decisions(C,ch,lo,hi)
    # Test-target mutation must not change either gate.
    target_mut=X.copy();target_mut[:,0]+=1e6
    assert all(np.array_equal(a,b) for a,b in zip((rr,ss),decisions(target_mut,H,lo,hi)))
    old,r0=old_scales(X,p)
    h,sq=old_scales(C,p)
    old["range_switch"]=np.where(rr,old["raw"],old["geometry"])
    old["stable_switch"]=np.where(ss,old["raw"],old["geometry"])
    # Add one explicitly separate conditional-calibration challenger.
    # Five active calibration windows is a guard for materializing its
    # multiplier, not a condition for reporting the source fold.
    activate=int(cs.sum())>=5
    m=q90((ca/sq)[cs],np.ones(int(cs.sum()))) if activate else None
    active=ss if activate else np.zeros(len(ss),bool)
    old["stable_split"]=np.where(active,r0*(m if activate else 0),old["geometry"])
    assert np.array_equal(old["stable_split"][~active],old["geometry"][~active])
    assert np.array_equal(old["stable_switch"][~ss],old["geometry"][~ss])
    assert np.array_equal(old["range_switch"][~rr],old["geometry"][~rr])
    # Placebo for the fixed switch: circular-shift only the action decisions
    # on this same walk, keeps active count and width predictions unchanged.
    cyc=[metric(np.where(np.roll(ss,k),old["raw"],old["geometry"]),ep)["interval_score"]
         for k in range(1,len(ss))] if 0<ss.sum()<len(ss) else []
    stats={k:metric(old[k],ep) for k in SCORE_METHODS}
    slices={}
    for k,mask in [("stable_active",ss),("stable_fallback",~ss)]:
        slices[k]={m:metric(old[m],ep,mask) for m in ("raw","geometry","stable_switch","smooth")}
    return dict(fit=t,calibration=c,evaluation=v,evaluated_windows=len(ep),
        fit_accuracy_interval_m=np.exp([lo,hi]).tolist(),cal_in_range=int(cr.sum()),
        cal_stable=int(cs.sum()),target_in_range=int(rr.sum()),target_stable=int(ss.sum()),
        target_stable_split_active=int(active.sum()),m_stable_split=m,
        fixed_switch_circular_placebo_n=len(cyc),fixed_switch_circular_placebo_score_mean=float(np.mean(cyc)) if cyc else None,
        scores=stats,slices=slices)
def run(data,ids):
    out={}
    for k in ("vienna_within","vienna_cal_to_p04","p04_cal_to_vienna"):
        rows=[]
        for t,c,v in permutations(VIENNA):
            a,b=(c,v) if k=="vienna_within" else ((c,"P04") if k=="vienna_cal_to_p04" else ("P04",v))
            rows.append(eval_one(data,t,a,b))
        fields=("interval_score","coverage","width","mae")
        w={}
        for v in sorted(set(r["evaluation"] for r in rows)):
            r=[x for x in rows if x["evaluation"]==v]
            w[v]=dict(n_windows=r[0]["evaluated_windows"],
                active={m:float(np.mean([u[m]/u["evaluated_windows"] for u in r]))
                       for m in ("target_in_range","target_stable","target_stable_split_active")},
                scores={m:{f:float(np.mean([u["scores"][m][f] for u in r])) for f in fields} for m in SCORE_METHODS})
        out[k]=dict(walks=w,n_distinct_evaluation_walks=len(w),rotations=rows,
            equal_walk_metrics={m:{f:float(np.mean([v["scores"][m][f] for v in w.values()])) for f in fields} for m in SCORE_METHODS},
            active_equal_walk={m:float(np.mean([v["active"][m] for v in w.values()]))
                              for m in ("target_in_range","target_stable","target_stable_split_active")})
    return dict(scope="source-development only; no forest or prospective/formal holdout",sources=ids,
                panels={k:{"n":len(x),"n_with_both_rolling":int(np.isfinite(h).all(1).sum())} for k,(x,h) in data.items()},regimes=out)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("vienna",type=Path);p.add_argument("p04",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();r=run(*load_sources(a.vienna,a.p04))
    a.out.write_text(json.dumps(r,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()

