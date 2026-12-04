"""Round 16 prospectively frozen, no-fit scoring of three public rig records."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from pmsd.design import Grid, block, budget, offsets, paired_score, ref_coverage_delta
from pmsd.tampere import NS, brackets
from scripts.vienna_inventory import selected, url
from scripts.vienna_pilot import gnsslogger, windows
from scripts.vienna_prospective import paths
from scripts.vienna_winter import LIMIT_CQ2D, PHASE, read_ref

EXPECTED = {"13": (11, 6, 5, 6), "24": (22, 16, 14, 16), "33": (15, 9, 9, 8)}
TOL = 550_000_000
GAP = 1_250_000_000
METRICS = ("coverage", "width_m", "absolute_error_m", "interval_score_m")
RADII = (.25, .5, 1.)
Z = NormalDist().inv_cdf(.95)


def members(n):
    if n != "33":
        return paths(n)
    p = "collected_data/15_01_2026/dataset_33/"
    return [p+k for k in ("description33.txt", "rover_trajectory_data/dataset_33_trajectory.txt",
                          "Pixel_7pro/gnss_log_2026_01_15_14_18_36.txt")]


def ecef(lla):
    lat, lon = np.deg2rad(lla[:, :2]).T
    h = lla[:, 2]
    a, e2 = 6378137., 6.6943799901413165e-3
    n = a/np.sqrt(1-e2*np.sin(lat)**2)
    return np.stack(((n+h)*np.cos(lat)*np.cos(lon), (n+h)*np.cos(lat)*np.sin(lon),
                     (n*(1-e2)+h)*np.sin(lat)), axis=-1)


def common_enu(lla, rxyz):
    xyz = ecef(lla)
    p,l = np.deg2rad(lla[0,:2])
    rotate = np.array([[-np.sin(l),np.cos(l),0.],
                       [-np.sin(p)*np.cos(l),-np.sin(p)*np.sin(l),np.cos(p)],
                       [np.cos(p)*np.cos(l),np.cos(p)*np.sin(l),np.sin(p)]])
    if (not np.isfinite(xyz).all() or not np.isfinite(rxyz).all() or
            any(np.any(np.abs(np.linalg.norm(v,axis=1)-6371000)>30000) for v in (xyz,rxyz))):
        raise ValueError("not earth-like finite ECEF coordinates")
    return tuple(((v-xyz[0])@rotate.T)[:,:2] for v in (xyz,rxyz))


def features(f):
    g, a, _, _, _ = gnsslogger(f)
    points, axes, utc, elapsed, at = [], [], [], [], []
    headers = {}
    with f.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.reader(stream):
            if not row:
                continue
            kind=row[0].removeprefix("#").strip()
            if kind not in {"Fix","UncalAccel"}:
                continue
            if row[0].startswith("#"):
                headers[kind] = {k:i for i,k in enumerate(row)}
                continue
            def value(k):
                return row[headers[kind][k]]
            if kind == "Fix":
                if value("Provider").casefold()!="gps" or value("MockLocation")!="0":
                    continue
                x,y = map(float, (value("LatitudeDegrees"),value("LongitudeDegrees")))
                if not (-90<x<90 and -180<y<180):
                    continue
                points.append((x,y,float(value("AltitudeMeters"))))
                utc.append(int(value("UnixTimeMillis"))*10**6)
                elapsed.append(int(value("elapsedRealtimeNanos")))
            else:
                v=tuple(float(value(f"UncalAccel{axis}Mps2")) for axis in "XYZ")
                if all(map(np.isfinite,v)):
                    axes.append(v)
                    at.append(int(value("elapsedRealtimeNanos")))
    anchor = np.sort(np.asarray(utc,dtype=np.int64)-elapsed)[len(utc)//2]
    if not np.array_equal(utc,g) or not np.array_equal(np.asarray(at,dtype=np.int64)+anchor,a):
        raise ValueError("feature and R15 parsers have different membership/clocks")
    return g, np.asarray(points), a, np.asarray(axes)


def nearest(t, q):
    k=int(np.searchsorted(t,q))
    j=min(range(max(0,k-1), min(k+1,len(t))), key=lambda i:(abs(int(t[i])-q),i))
    return j if abs(int(t[j])-q)<=TOL else None


def score_frame(r, rp, q, rxyz, g, lla):
    pe,re=common_enu(lla,rxyz)
    ds=[np.linalg.norm(np.diff(x,axis=0),axis=1) for x in (re,rp)]
    step=float(np.percentile(np.abs(ds[0]-ds[1]),95))
    pair=[np.linalg.norm(pe[i]-re[j]) for j,t in enumerate(r) if q[j]==PHASE
          and (i:=nearest(g,int(t))) is not None]
    med=float(np.median(pair)) if pair else None
    diag=dict(qualified_nearest_pairs=len(pair),median_unadjusted_phone_rover_separation_m=med,
              rover_p95_consecutive_horizontal_step_discrepancy_m=step)
    diag["pass"]=len(pair)>=30 and med<=20 and step<=.25
    return pe,re,diag


def predict(grid, length, av, bv, ma, mb, use_b):
    # Precision of conditioned independent increments, no hidden data read.
    T=24
    sd=np.full(T,.45)
    if use_b:
        for j in grid.domain:
            if j not in mb and len(bv[j]):
                activity=np.std(np.linalg.norm(bv[j],axis=1))
                sd[j-1]=.30+.30*np.clip(activity,0,1)
    w=1/sd**2
    J=np.diag(w[:-1]+w[1:])-np.diag(w[1:-1],1)-np.diag(w[1:-1],-1)
    h=np.zeros(T-1)
    h[-1]=length*w[-1]
    for j in grid.domain:
        if j not in ma and len(av[j]):
            J[j-1,j-1]+=1/9
            h[j-1]+=float(np.mean(av[j]))/9
    unit=np.zeros(T-1)
    k=grid.q-1
    unit[k]=1
    post=np.linalg.solve(J,np.column_stack((h,unit)))
    m=float(post[k,0])
    d=float(Z*np.sqrt(post[k,1]))
    return (m-d,m,m+d)


def cells(t,x,grid):
    starts=grid.start_ns+np.array(grid.domain)*NS
    a=np.searchsorted(t,starts)
    b=np.searchsorted(t,starts+NS)
    return {j:x[i:k] for j,i,k in zip(grid.domain,a,b)}


def target(r,re,tm,origin,u):
    i,j=brackets(r,tm,GAP)
    xx=re[i] if i==j else re[i]+(re[j]-re[i])*((tm-int(r[i]))/int(r[j]-r[i]))
    return float((xx-origin)@u)


def describe(rows, unit="windows"):
    out={}
    for key in sorted({k for d in rows for k in d}):
        a=np.array([d[key] for d in rows if key in d])
        out[key]={unit:len(a),"mean":a.mean(axis=0).tolist()}
    return out


def setup(raw,n):
    _,ref,phone = (raw/k for k in members(n))
    r,rp,role,cq=read_ref(ref)
    with ref.open(encoding="utf-8-sig",newline="") as f:
        rr=list(csv.DictReader(f,delimiter="\t"))
    rxyz=np.array([[float(x["WGS84 "+k].replace(",",".")) for k in "XYZ"] for x in rr])
    g,lla,a,acc=features(phone)
    qs=np.where((role==PHASE)&(cq<=LIMIT_CQ2D),PHASE,"excluded")
    pe,re,frame=score_frame(r,rp,qs,rxyz,g,lla)
    span=(max(g[0],a[0],r[0]),min(g[-1],a[-1],r[-1]))
    sup={s:windows(g,a,r+s*NS,rp,qs,span,True,required_role=PHASE,return_sign_ids=True) for s in (0,-1,1)}
    counts,eligible,dual=sup[0]
    robust=eligible&sup[-1][1]&sup[1][1]
    if (counts["attempted"],len(eligible),len(dual),len(robust))!=EXPECTED[n]:
        raise ValueError("R15 eligibility does not reproduce: "+n)
    return g,a,r,pe,re,acc,eligible,dual,robust,frame


def one_rig(data, collect=None, mirror_mode=None, pair_diagnostic=None):
    if pair_diagnostic is not None and (mirror_mode != "exact" or collect is None):
        raise ValueError("paired diagnostics require mirror_mode=exact and collect")
    if mirror_mode not in (None, "support", "exact"):
        raise ValueError("unknown mirror mode")
    g,a,r,pe,re,acc,eligible,dual,robust,frame=data
    result=Counter()
    rows=[]
    diagnostics=[]
    for s in sorted(eligible):
        grid=Grid(s,s+24*NS,NS)
        left,right=(nearest(g,int(t)) for t in (s,grid.end_ns))
        if left is None or right is None:
            result["endpoint_unavailable"]+=1
            continue
        if any(grid.index(int(g[k])) in grid.domain for k in (left,right)):
            raise ValueError("endpoint could leak into mask")
        origin=pe[left]
        length=np.linalg.norm(pe[right]-origin)
        if length<2:
            result["phone_chord_below_2m"]+=1
            continue
        u=(pe[right]-origin)/length
        av=cells(g,(pe-origin)@u,grid)
        bv=cells(a,acc,grid)
        w=block(grid,10)
        shift=offsets(grid,w,{j:[()]*len(v) for j,v in bv.items()})
        if not shift or grid.q not in w or not len(av[grid.q]) or not len(bv[grid.q]):
            raise ValueError("mask support changed after feature construction")
        if mirror_mode is not None:
            mirrored = {k:v for k,v in shift.items() if -k in shift}
            if not mirrored:
                continue
            if mirror_mode == "exact":
                shift = mirrored
        result["scored"]+=1
        result["both_signs"]+=int(s in dual)
        result["time_robust"]+=int(s in robust)
        tm=s+12*NS
        y={k:target(r+k*NS,re,tm,origin,u) for k in ((0,-1,1) if s in robust else (0,))}
        A=predict(grid,length,av,bv,w,(),False)
        S=predict(grid,length,av,bv,w,w,True)
        d={"endpoint_mae":[abs(length/2-y[0])],"a_only":paired_score(A,y[0])}
        shifted = {} if pair_diagnostic is not None else None
        for sign in (-1,1):
            oo=[]
            for k,(v,exchange) in shift.items():
                if k*sign<0:
                    continue
                assert exchange>0 and grid.q in v and budget(bv,w)==budget(bv,v)
                O=predict(grid,length,av,bv,w,v,True)
                assert A==predict(grid,length,av,bv,w,v,False)
                assert S==predict(grid,length,{j:x+1000 if j in w else x for j,x in av.items()},
                                  {j:x*1000 if j in w else x for j,x in bv.items()},w,w,True)
                assert O==predict(grid,length,{j:x+1000 if j in w else x for j,x in av.items()},
                                  {j:x*1000 if j in v else x for j,x in bv.items()},w,v,True)
                result["offsets_passed_controls"]+=1
                oo.append(O)
                if shifted is not None:
                    shifted[k] = O
            if not oo:
                continue
            tag="left" if sign<0 else "right"
            for k,truth in y.items():
                hi=np.array(paired_score(S,truth))
                off=np.mean([paired_score(p,truth) for p in oo],axis=0)
                suffix=f"{tag}/label_shift_{k:+d}s"
                d["sync/"+suffix]=hi
                d["offset/"+suffix]=off
                d["delta/"+suffix]=hi-off
                if k==0 and s in robust:
                    d["delta/"+tag+"/robust_nominal"]=hi-off
            for rad in RADII:
                d[f"coverage_delta_bound/{tag}/radius_{rad:g}m"]=np.mean(
                    [ref_coverage_delta(S,p,y[0]-rad,y[0]+rad) for p in oo],axis=0)
        rows.append(d)
        if shifted is not None:
            diagnostics.append(pair_diagnostic(S, shifted, y))
    summary = describe(rows)
    if collect is not None:
        if pair_diagnostic is not None:
            for row, diagnostic in zip(rows, diagnostics, strict=True):
                row["attribution"] = diagnostic
        collect.extend(rows)
    return dict(frame=frame, counts=dict(result), aggregates=summary)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    manifest=a.raw/"r16_manifest.json"
    if a.download:
        m=selected("april",a.raw,[x for n in EXPECTED for x in members(n)],max_bytes=23*1024**2)
        manifest.write_text(json.dumps(m,indent=2)+"\n")
    z={n:setup(a.raw,n) for n in EXPECTED}
    out=dict(source=url("april"), license="CC-BY-4.0", extraction=json.loads(manifest.read_text()),
             metric_order=METRICS, frame_gates={n:d[-1] for n,d in z.items()})
    if all(v[-1]["pass"] for v in z.values()):
        out["by_rig"]={n:one_rig(d) for n,d in z.items()}
        tables=[d["aggregates"] for d in out["by_rig"].values()]
        out["equal_rig_mean"]=describe([{k:x["mean"] for k,x in d.items()} for d in tables],unit="rigs")
        out["mode"]="prospective no-fit descriptive scoring"
    else:
        out["mode"]="predeclared frame gate failed; no scoring"
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
