"""F149 portable score runner; publication inputs remain private and provenance is audited separately."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re

import numpy as np
from pmsd.design import Grid, block, offsets, budget
from pmsd.tampere import brackets
from scripts.vienna_score import NS, GAP, nearest, target
from scripts.pedroam_calibration.f134_pilot_a.pilot_a import probabilities
from scripts.pedroam_calibration import f148_placebo as P

ROOT = Path(__file__).resolve().parents[2]
FIT = ROOT / "results/pedroam_calibration/F134_lock_summary.json"
PROTOCOL = "28d4d7832ed491aed258da6b268d4bc6923e3d6b"
HEX = re.compile(r"[a-f0-9]{64}")

def read_npz(fn, names):
    with np.load(fn,allow_pickle=False) as z:
        assert set(z.files)==set(names), (fn.name, z.files)
        return tuple(z[n] for n in names)

def validate_ns(x, strict=True):
    assert x.ndim==1 and x.dtype==np.int64 and len(x)>1
    delta=np.diff(x)
    assert np.all(delta>0 if strict else delta>=0)

def binding(manifest, obs, time):
    m=json.loads(manifest.read_bytes())
    assert m["kind"] in ("new_independent_handheld_walk","synthetic_smoke")
    assert all(m[k].strip() for k in ("walk_id","producer_run","split_evidence","clock_evidence","frame_evidence"))
    assert HEX.fullmatch(m["reference_xy_sha256"])
    assert m["native_npz_sha256"]==P.sha(obs) and m["reference_time_npz_sha256"]==P.sha(time)
    assert P.sha(FIT)==P.LOCK
    return m, dict(manifest=P.sha(manifest), native=P.sha(obs), reference_time=P.sha(time),
                   sealed_reference=m["reference_xy_sha256"], frozen_fit=P.LOCK,
                   runner=P.sha(Path(__file__)), placebo_code=P.sha(Path(P.__file__)),
                   protocol_commit=PROTOCOL)

def freeze(raw, manifest, obs, time):
    m, bindings = binding(manifest,obs,time)
    pin=json.loads(FIT.read_bytes())
    assert all(P.sha(raw/n)==h for n,h in pin["source_files"].items())
    R={k:[w["arms"] for w in P.candidates(raw,k)] for k in P.WALKS}
    assert {k:len(v) for k,v in R.items()}==pin["fit"]["fit_counts"]
    fit=pin["fit"]
    g,xy,a,acc=read_npz(obs,("fix_ns","fix_xy_m","imu_ns","imu_xyz_mps2"))
    gt,valid=read_npz(time,("ref_ns","valid"))
    for x,strict in ((g,True),(a,False),(gt,True)):
        validate_ns(x,strict)
    assert valid.dtype==bool and valid.shape==gt.shape
    rt=gt[valid]
    assert len(rt)>1
    assert xy.shape==(len(g),2) and acc.shape==(len(a),3)
    assert np.isfinite(xy).all() and np.isfinite(acc).all()
    magnitudes=np.linalg.norm(acc,axis=1)
    beg=max(g[0],a[0],rt[0]); end=min(g[-1],a[-1],rt[-1])
    rows=[]; rejected=Counter()
    for s in range((int(beg)//NS+31)*NS,int(end)-24*NS+1,24*NS):
        mid=s+12*NS; gr=Grid(s,s+24*NS,NS)
        bi=brackets(gt,mid,GAP)
        if bi is None or not all(valid[j] for j in bi):
            rejected["no_qualified_reference_bracket"]+=1; continue
        ia,ib=(nearest(g,t) for t in (s,s+24*NS))
        if ia is None or ib is None:
            rejected["no_phone_endpoints"]+=1; continue
        vec=xy[ib]-xy[ia]; L=np.linalg.norm(vec)
        if L<2:
            rejected["short_chord"]+=1; continue
        unit=vec/L
        A={j:(xy[(g>=s+j*NS)&(g<s+(j+1)*NS)]-xy[ia])@unit-j/24*L for j in gr.domain}
        B={j:magnitudes[(a>=s+j*NS)&(a<s+(j+1)*NS)] for j in gr.domain}
        if not len(A[gr.q]) or not len(B[gr.q]):
            rejected["no_native_center_support"]+=1; continue
        w=set(block(gr,10)); ks=offsets(gr,tuple(sorted(w)),{j:x.tolist() for j,x in B.items()})
        mags=[k for k in ks if k>0 and -k in ks]
        if not mags:
            rejected["no_exact_mirror"]+=1; continue
        mag=min(mags)
        def ap(side):
            z=[A[j] for j in gr.domain if j not in w and side*(j-gr.q)>0 and len(A[j])]
            return float(np.median(np.concatenate(z))) if z else 0.
        pred={}
        for sign in (-1,1):
            v=set(ks[sign*mag][0]); h=w|v
            assert gr.q in (w&v) and budget(B,w)==budget(B,v)
            common=[L/24,ap(-1),ap(1)]
            for side in (-1,1):
                common+=P.stat([B[j] for j in gr.domain if j not in h and side*(j-gr.q)>0])
            for arm, keys in (("sync",v-w),("shift",w-v)):
                native=P.blocks(B,keys)
                assert gr.q not in keys
                c,f=P.features(common,()),P.features(common,native)
                np.testing.assert_equal(f,P.features(common,P.replace(native,native)))
                probs=probabilities(fit,[c,f],L/24)
                placebo={}
                for k,d in R.items():
                    fs=[]
                    for source_window in d:
                        sham=P.replace(native,source_window[sign,arm][1])
                        if sham is None:
                            continue
                        df=P.features(common,sham)
                        np.testing.assert_array_equal(df[:-2],f[:-2])
                        assert df[-1]==f[-1]==1
                        fs.append(df)
                    if fs:
                        placebo[k]=probabilities(fit,fs,L/24)["revisions"]
                pred[f"{sign}/{arm}"]=dict(coarse=probs["revisions"][0],native=probs["revisions"][1],
                    prevalence=probs["prevalence"][0],speed=probs["endpoint_speed"][0],placebo=placebo)
        rows.append(dict(mid=mid,endpoints=[ia,ib],mag=mag,pred=pred))
    return dict(bindings=bindings,kind=m["kind"],walk_id=m["walk_id"],rejected=dict(rejected),
                forecasts=rows)

def persist(x,fn):
    with fn.open("x") as w:
        w.write(json.dumps(x,sort_keys=True,indent=2,allow_nan=False)+"\n")

def average(v):
    return dict(zip(P.METRICS,np.mean(v,axis=0).tolist())) if v else None

def evaluate(lock, obs, time, ref):
    _,xy,_,_=read_npz(obs,("fix_ns","fix_xy_m","imu_ns","imu_xyz_mps2"))
    gt,valid=read_npz(time,("ref_ns","valid"))
    assert P.sha(ref)==lock["bindings"]["sealed_reference"]
    (rp_full,)=read_npz(ref,("ref_xy_m",))
    assert rp_full.shape==(len(gt),2) and np.isfinite(rp_full[valid]).all()
    rows=[]
    for w in lock["forecasts"]:
        ia,ib=w["endpoints"]; o=xy[ia]; v=xy[ib]-o; L=np.linalg.norm(v)
        bi=brackets(gt,w["mid"],GAP)
        assert bi is not None and all(valid[j] for j in bi)
        y=int(target(gt,rp_full,w["mid"],o,v/L)<=L/2)
        z={}
        for k,p in w["pred"].items():
            z[k]={n:P.score(p[n],y) for n in ("native","coarse","prevalence","speed")}
            if p["placebo"]:
                z[k]["placebo"]=np.mean([P.score(q,y).mean(axis=0) for q in p["placebo"].values()],axis=0)
        rows.append(z)
    base={}; place={}; direct={}
    pairs=[("native","placebo"),("native","coarse"),("placebo","coarse")]
    for s,arm in P.BRANCHES:
        k=f"{s}/{arm}"
        base[k]=dict(windows=len(rows),diffs={f"native_minus_{n}":average([r[k]["native"]-r[k][n] for r in rows]) for n in ("prevalence","speed")})
        place[k]={}
        for support in ("branch","all_four"):
            group=[r[k] for r in rows if "placebo" in r[k] and
                   (support=="branch" or all("placebo" in v for v in r.values()))]
            place[k][support]=dict(windows=len(group),diffs={f"{i}_minus_{j}":average([x[i]-x[j] for x in group]) for i,j in pairs})
        if arm=="sync":
            direct[str(s)]=average([r[k]["native"]-r[f"{s}/shift"]["native"] for r in rows])
    return dict(kind=lock["kind"],walk_id=lock["walk_id"],eligible_windows=len(rows),rejected=lock["rejected"],
                placebo=place,baseline=base,sync_minus_shift=direct,bindings=lock["bindings"])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["freeze","score"])
    for k in ("source","manifest","obs","time","lock"):
        p.add_argument(k,type=Path)
    p.add_argument("--lock-sha");p.add_argument("--ref",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.phase=="freeze":
        assert a.ref is None and a.out is None and a.lock_sha is None
        z=freeze(a.source,a.manifest,a.obs,a.time)
        persist(z,a.lock)
        print("lock_sha256",P.sha(a.lock),"eligible_windows",len(z["forecasts"]))
    else:
        assert a.ref is not None and a.out is not None and P.sha(a.lock)==a.lock_sha
        old=json.loads(a.lock.read_bytes())
        assert old==freeze(a.source,a.manifest,a.obs,a.time), "input-only reconstruction differs"
        result=evaluate(old,a.obs,a.time,a.ref)
        persist(result,a.out)
        print(result["kind"],"eligible_windows",result["eligible_windows"])

if __name__=="__main__":
    main()
