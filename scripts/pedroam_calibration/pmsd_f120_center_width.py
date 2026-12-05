"""F120: source-only crossed center/width attribution; no external/test labels."""
import argparse, json, zipfile
from itertools import permutations
from pathlib import Path
import numpy as np
from pmsd.tampere import NS,xy
from scripts.vienna_score import features,members,setup
from scripts.pedroam_calibration.pmsd_f116_whole_walk import (
    GN,MOTION,REF,P04_SHA,Z,anchor_record,fit_all,qrows,raw_q,sha,subset,var,raw_features)
from scripts.pmsd_pedroam_calibration_support import phone,ref,text

V=("13","24","33")

def panel(g,pe,q,r,rp,valid,ids):
    X=np.asarray([anchor_record(z,g,pe,q,r,rp,valid) for z in ids])
    endpoint=np.array([np.linalg.norm(pe[z[2]]-pe[z[1]])/2 for z in ids])
    bridge=X[:,7]
    y=X[:,0]+bridge
    assert np.isfinite(X).all() and np.isfinite(endpoint).all()
    np.testing.assert_allclose(y-bridge,X[:,0],rtol=0,atol=3e-14)
    return X, np.stack((y-endpoint,X[:,0]))
def load_source(src,p04):
    man={x["path"]:x["sha256"] for x in json.loads((src/"r16_manifest.json").read_text())["member_checks"]}
    for rel,h in man.items():assert sha(src/rel)==h
    dataset={}
    for n in V:
        g,a,r,pe,re,_,_,dual,_,frame=setup(src,n)
        assert frame["pass"]
        file=src/members(n)[2];gg,ll,_,_=features(file);assert np.array_equal(g,gg)
        q=raw_q(file,g,ll);valid=np.ones(len(r),bool)
        ids,_=subset(g,pe,a,r,valid,q,lambda x:x,allowed=dual)
        dataset[n]=panel(g,pe,q,r,re,valid,ids)
    assert sha(p04)==P04_SHA
    with zipfile.ZipFile(p04) as z:
        g,ll,a,_,_=phone(z,GN,MOTION)
        with text(z,GN) as f:tg,lg,q=qrows(f)
        assert np.array_equal(tg,g) and np.array_equal(lg,ll)
        r,rl,_=ref(z,REF)
    pe,rp=xy(ll,rl[0]),xy(rl,rl[0]);valid=np.ones(len(r),bool)
    ids,_=subset(g,pe,a,r,valid,q,lambda lo:(int(lo)//NS+31)*NS)
    dataset["P04"]=panel(g,pe,q,r,rp,valid,ids)
    assert {n:len(x[0]) for n,x in dataset.items()}=={"13":5,"24":14,"33":9,"P04":12}
    return dataset,dict(source_vienna_member_hashes=man,p04_archive_sha=P04_SHA)
def metrics(err,h):
    miss=np.maximum(np.abs(err)-h,0)
    return dict(n=len(err),signed_error=float(np.mean(err)),MAE=float(np.mean(np.abs(err))),
        coverage=float(np.mean(miss==0)),width=float(np.mean(2*h)),outside_penalty=float(20*np.mean(miss)),
        interval_score=float(np.mean(2*h+20*miss)))
def factor(A,B):
    matrix=[[A[0],B[0]],[A[1],B[1]]]
    def d(key):
        s00,s01,s10,s11=[z[key] for a in matrix for z in a]
        c0=s10-s00;c1=s11-s01;w0=s01-s00;w1=s11-s10
        assert np.isclose(.5*(c0+c1+w0+w1),s11-s00,atol=1e-8)
        return dict(center_at_geometry=c0,center_at_candidate=c1,width_at_endpoint=w0,
                    width_at_bridge=w1,center_shapley=.5*(c0+c1),width_shapley=.5*(w0+w1),
                    interaction=c1-c0,joint=s11-s00)
    return {k:d(k) for k in ("interval_score","coverage","outside_penalty")}
def controls():
    # Proper score can change from movement of the center or change in width,
    # and the mechanism may interact even for a single fixed hidden position.
    E=np.array([[2.],[1.]])
    a=[metrics(e,np.array([1.])) for e in E]
    b=[metrics(e,np.array([2.])) for e in E]
    f=factor(a,b)["interval_score"]
    assert f["center_at_geometry"]==-20 and f["center_at_candidate"]==0 and f["width_at_bridge"]==2 and f["interaction"]==20
def fold(d,t,c,e):
    F=d[t][0];C=d[c][0];X,E=d[e]
    p=fit_all([F],[C])
    g=np.sqrt(var(X,p["geometry"]))*p["geometry_q"]
    raw=np.sqrt(var(X,p["challenger"]))*p["challenger_q"]
    plain=Z*np.sqrt(var(X,[np.log(1.15),0.]))
    FF=np.c_[np.ones(len(X)),(raw_features(X)-p["smooth_center"])/p["smooth_scale"]]
    smooth=np.exp(FF@p["smooth_coef"])*p["smooth_q"]
    assert np.isfinite(np.array([g,raw,plain,smooth])).all()
    S={k:[metrics(r,h) for r in E] for k,h in (("geometry",g),("quality",raw),("plain",plain),("smooth",smooth))}
    for k,part in S.items():
        assert part[0]["width"]==part[1]["width"]
        for i in (0,1):assert part[i]["MAE"]==S["geometry"][i]["MAE"]
    return dict(fit=t,calibration=c,evaluation=e,n=len(X),metrics=S,
        contrasts={k:factor(S["geometry"],S[k]) for k in ("quality","plain","smooth")})
def average(records):
    if isinstance(records[0],dict):
        return {k:average([r[k] for r in records]) for k in records[0]}
    if isinstance(records[0],list):
        return [average([r[i] for r in records]) for i in range(len(records[0]))]
    return float(np.mean(records))
def run(d,hashes):
    controls()
    regimes={}
    for k in ("vienna_within","vienna_cal_to_p04","p04_cal_to_vienna"):
        rows=[]
        for t,c,v in permutations(V):
            a,b=(c,v) if k=="vienna_within" else ((c,"P04") if k=="vienna_cal_to_p04" else ("P04",v))
            rows.append(fold(d,t,a,b))
        walkers={}
        for w in sorted(set(r["evaluation"] for r in rows)):
            z=[r for r in rows if r["evaluation"]==w]
            walkers[w]={k:average([r[k] for r in z]) for k in ("metrics","contrasts")}
        regimes[k]=dict(walks=walkers,rotations=rows,equal_walk=average(list(walkers.values())))
    return dict(evidence="source only; no formal or prospective holdout read",source_hashes=hashes,
        center_order=["endpoint_linear","two_anchor_bridge"],regimes=regimes)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("vienna",type=Path);p.add_argument("p04",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(run(*load_source(a.vienna,a.p04)),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()

