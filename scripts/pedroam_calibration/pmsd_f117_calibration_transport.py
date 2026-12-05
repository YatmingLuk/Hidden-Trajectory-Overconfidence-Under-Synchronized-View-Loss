"""F117 source-side calibration transport; no path to any prospective evaluation data."""
import argparse, csv, json, zipfile
from itertools import permutations
from pathlib import Path
from statistics import NormalDist
import numpy as np
from scipy.optimize import minimize
from scripts.pedroam_calibration.pmsd_f116_whole_walk import (
    GN, MOTION, P04_SHA, cal_p04, fit_rig, members, qrows, q90, sha, var, NS)
from scripts.pmsd_pedroam_calibration_support import text
from scripts.vienna_pilot import gnsslogger

VIENNA=("13","24","33")
METHODS=("geometry","raw","prefix_ratio","prefix_rank")
Z=NormalDist().inv_cdf(.95)
def prefix(t,q,start):
    keep=(t>=start)&(t<start+30*NS)&np.isfinite(q)&(q>0)
    z=np.sort(q[keep]); assert len(z)>=10
    return z
def load_sources(root,p04):
    man={v["path"]:v["sha256"] for v in json.loads((root/"r16_manifest.json").read_text())["member_checks"]}
    for n in VIENNA:
        for file in members(n):assert sha(root/file)==man[file]
    data={}; p={}
    for n in VIENNA:
        f=root/members(n)[2]
        g,a,*_=gnsslogger(f)
        with f.open(encoding="utf-8-sig",newline="") as x:t,_,q=qrows(x)
        assert np.array_equal(t,g)
        p[n]=prefix(t,q,max(t[0],a[0]))
        data[n]=fit_rig(root,n)[0]
    assert sha(p04)==P04_SHA
    with zipfile.ZipFile(p04) as z:
        with text(z,GN) as f:t,_,q=qrows(f)
        with text(z,MOTION) as f:a=int(next(csv.DictReader(f))["time"])
    p["P04"]=prefix(t,q,max(t[0],a));data["P04"]=cal_p04(p04)[0]
    assert all(len(x)>0 and np.isfinite(x).all() for x in data.values())
    return data,p,man
def encode(x,base,method,c=1.):
    x=x.copy()
    if method=="geometry":
        x[:,4:6]=0;return x
    z=np.exp(x[:,4:6])*c
    b=base*c
    if method=="raw":out=np.log(z)
    elif method=="prefix_ratio":out=np.clip(np.log(z/np.median(b)),-np.log(4),np.log(4))
    elif method=="prefix_rank":
        b0=np.searchsorted(b,z,side="left");b1=np.searchsorted(b,z,side="right")
        f=np.clip((.5*(b0+b1)+.5)/(len(b)+1),.05,.95)
        out=np.log(f/(1-f))
    else:raise ValueError(method)
    x[:,4:6]=out
    return x
def props(f,fit_n,cal_n,eva_n):
    d={}
    for method in METHODS:
        a,b,c=(f[n][method] for n in (fit_n,cal_n,eva_n))
        def fun(th):
            vv=var(a,th)
            return float(np.mean(np.log(vv)+a[:,0]**2/vv)/2)
        hi=0. if method=="geometry" else 3.
        fit=minimize(fun,[0.,0.],bounds=[(-4,8),(0,hi)],method="L-BFGS-B")
        assert fit.success
        p=fit.x
        ss=np.sqrt(var(b,p));mult=q90(np.abs(b[:,0])/ss,np.ones(len(b)))
        width=mult*np.sqrt(var(c,p))
        d[method]=dict(scale=width,coeff=p.tolist(),cal_multiplier=mult)
    cc=f[eva_n]["geometry"]
    d["plain"]=dict(scale=Z*np.sqrt(var(cc,[np.log(1.15),0.])))
    out={}
    for method,val in d.items():
        w=val.pop("scale")
        e=np.abs(cc[:,0]);s=2*w+20*np.maximum(e-w,0);bound=(e<=w)
        out[method]=dict(interval_score=float(np.mean(s)),coverage=float(np.mean(bound)),n_covered=int(bound.sum()),
            mean_width=float(2*np.mean(w)),shared_center_mae=float(np.mean(e)),**val)
    return out
def aggregate(rows):
    ks=("interval_score","coverage","mean_width","shared_center_mae")
    # Collapse reused fit/calibration directions inside the physical evaluation walk first.
    phys={}
    for current in sorted(set(x["evaluation"] for x in rows)):
        here=[x["methods"] for x in rows if x["evaluation"]==current]
        phys[current]={m:{j:float(np.mean([a[m][j] for a in here])) for j in ks} for m in here[0]}
    return dict(n_unique_evaluation_walks=len(phys),n_model_rotations=len(rows),
        per_walk=phys, equal_walk_mean={m:{j:float(np.mean([a[m][j] for a in phys.values()])) for j in ks} for m in (*METHODS,"plain")})
def run(data,p,man):
    f={n:{m:encode(x,p[n],m) for m in METHODS} for n,x in data.items()}
    checks={}
    for k in data:
        checks[k]={m:float(np.max(np.abs(encode(data[k],p[k],m,30.)[:,4:6]-f[k][m][:,4:6])))
                    for m in METHODS}
        assert max(checks[k][m] for m in ("prefix_ratio","prefix_rank"))<1e-12
    cycles=[]
    for t,c,e in permutations(VIENNA):
        for how,cal,eva in (("vienna_within",c,e),("vienna_cal_to_p04",c,"P04"),("p04_cal_to_vienna","P04",e)):
            cycles.append(dict(regime=how,fit=t,calibration=cal,evaluation=eva,n_eval_windows=len(data[eva]),methods=props(f,t,cal,eva)))
    regimes={k:aggregate([x for x in cycles if x["regime"]==k]) for k in sorted({x["regime"] for x in cycles})}
    anchors={n:dict(n_windows=len(x),n_prefix=len(p[n]),prefix_accuracy_q05_q50_q95=np.quantile(p[n],[.05,.5,.95]).tolist(),
        window_accuracy_q05_q50_q95=np.quantile(np.exp(x[:,4:6]),[.05,.5,.95]).tolist(),
        prefix_rank_clip_fraction=float(np.mean(np.abs(f[n]["prefix_rank"][:,4:6])>=np.log(19)-1e-10)),
        prefix_ratio_clip_fraction=float(np.mean(np.abs(f[n]["prefix_ratio"][:,4:6])>=np.log(4)-1e-10))) for n,x in data.items()}
    return dict(vienna_source_hashes=man,p04_archive_sha256=P04_SHA,scope="four already designated source-side acquisitions only; no forest/old/prospective holdout",
        anchors_and_prefix=anchors, rescale_30_max_feature_difference=checks, rotations=cycles, regimes=regimes)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("vienna",type=Path);p.add_argument("p04",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(run(*load_sources(a.vienna,a.p04)),sort_keys=True,separators=(",",":"))+"\n")
if __name__=="__main__":main()

