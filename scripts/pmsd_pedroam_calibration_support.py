import argparse,csv,io,json,zipfile
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

import numpy as np
from pmsd.design import Grid,block,offsets,budget
from pmsd.tampere import brackets,xy
from scripts.vienna_score import cells,nearest,NS

M=10**6
GPS_UNIX=315964800
LEAP=18

def q(a):
    x=np.asarray(a,dtype=float)
    x=x[np.isfinite(x)]
    return None if not len(x) else np.quantile(x,[.5,.95,1.]).tolist()

def text(z,n):
    return io.TextIOWrapper(z.open(n),encoding="utf-8-sig",newline="")

def phone(z,n,motion):
    f=[]; b=[]; clocks={}
    hdr={}
    with text(z,n) as stream:
        for row in csv.reader(stream):
            if not row:
                continue
            tag=row[0].removeprefix("#").strip()
            if tag not in ("Fix","Raw","UncalAccel"):
                continue
            if row[0].startswith("#"):
                hdr[tag]={k:i for i,k in enumerate(row)}
                continue
            def x(k):
                return row[hdr[tag][k]]
            if tag=="Fix" and x("Provider").lower()=="gps" and x("MockLocation")=="0":
                f.append((int(x("UnixTimeMillis"))*M,int(x("elapsedRealtimeNanos")),
                          float(x("LatitudeDegrees")),float(x("LongitudeDegrees"))))
            if tag=="UncalAccel":
                v=[float(x("UncalAccel"+j+"Mps2")) for j in "XYZ"]
                if np.isfinite(v).all():
                    b.append((int(x("utcTimeMillis"))*M,int(x("elapsedRealtimeNanos")),*v))
            if tag=="Raw":
                app=int(x("utcTimeMillis"))*M
                if app not in clocks and x("FullBiasNanos"):
                    gps=int(x("TimeNanos"))-int(x("FullBiasNanos"))-int(float(x("BiasNanos") or 0))
                    clocks[app]=gps+(GPS_UNIX-LEAP)*NS
    assert f and clocks and not b  # this release uses separate motion logger
    f.sort()
    with text(z,motion) as mm:
        for row in csv.DictReader(mm):
            v=tuple(float(row[k]) for k in "xyz")
            if np.isfinite(v).all():
                b.append((int(row["time"]),int(Decimal(row["seconds_elapsed"])*NS),*v))
    assert b
    b.sort(key=lambda r:r[0])
    gg=np.array([r[0] for r in f],dtype=np.int64)
    anchors=np.array([t-e for t,e,*_ in f],dtype=np.int64)
    anchor=np.sort(anchors)[len(anchors)//2]
    bt=np.array([u for u,e,*_ in b],dtype=np.int64)
    motion_relative_anchor=np.array([u-e for u,e,*_ in b],dtype=np.int64)
    assert (np.diff(gg)>0).all() and (np.diff(bt)>0).all()
    return gg,np.array([p[2:] for p in f]),bt,np.array([p[2:] for p in b]),{
        "raw_clock_epochs":len(clocks),"phone_fix_anchor_abs_ms":q(abs(anchors-anchor)/M),
        "motion_relative_to_utc_anchor_residual_abs_ms":q(abs(motion_relative_anchor-np.sort(motion_relative_anchor)[len(b)//2])/M),
        "phone_raw_hardware_vs_app_utc_abs_ms":q(np.array([abs(k-v)/M for k,v in clocks.items()]))}

def ref(z,n):
    a=[]; all_methods=Counter(); dt=[]; span=[]; delta=[]
    with text(z,n) as f:
        for r in csv.DictReader(f):
            all_methods[r["match_method"]]+=1
            t=int(Decimal(r["observation_utc_seconds"])*NS)
            gps=(Decimal(r["gps_week"])*604800+Decimal(r["gps_seconds"])+GPS_UNIX-LEAP)*NS
            delta.append(abs(t-int(gps))/M)
            if r["gt_valid"].lower() not in ("true","1","1.0"):
                continue
            a.append((t,float(r["gt_latitude"]),float(r["gt_longitude"])))
            if r["nearest_time_difference_s"]:
                dt.append(abs(float(r["nearest_time_difference_s"])))
            if r["interpolation_span_s"]:
                span.append(float(r["interpolation_span_s"]))
    assert a and np.isfinite(np.asarray([x[1:] for x in a])).all()
    a.sort()
    t=np.array([r[0] for r in a],dtype=np.int64)
    assert (np.diff(t)>0).all()
    return t,np.array([r[1:] for r in a]),{
        "rows_all":sum(all_methods.values()),"methods":dict(all_methods),
        "gt_valid_count":len(a),"utc_vs_gpst_abs_ms":q(delta),
        "nearest_reference_time_difference_s":q(dt),"reference_interp_span_s":q(span)}

def screen(gt,g,a,b,rt,r):
    o=r[0]
    g,r=xy(g,o),xy(r,o)
    lo=max(gt[0],a[0],rt[0]); hi=min(gt[-1],a[-1],rt[-1])
    cnt=Counter(); sep=[]
    for t,(x,y) in zip(rt,r,strict=True):
        j=nearest(gt,int(t))
        if j is not None:
            sep.append(float(np.linalg.norm(g[j]-[x,y])))
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        cnt["attempted"]+=1
        grid=Grid(s,s+24*NS,NS)
        q0=brackets(rt,s+12*NS,1250000000)
        if q0 is None:
            cnt["no_published_valid_midpoint_bracket"]+=1;continue
        i,j=(nearest(gt,t) for t in (s,s+24*NS))
        if i is None or j is None or np.linalg.norm(g[i]-g[j])<2:
            cnt["phone_endpoint_unavailable_or_short"]+=1;continue
        aa=cells(gt,g,grid); bb=cells(a,b,grid)
        if not len(aa[grid.q]) or not len(bb[grid.q]):
            cnt["scoring_cell_not_observed_in_both_native_views"]+=1;continue
        w=block(grid,10)
        x=offsets(grid,w,{k:[()]*len(v) for k,v in bb.items()})
        if not x:
            cnt["no_exact_positive_exchange"]+=1;continue
        cnt["paired"]+=1
        cnt["earlier_only"]+=int(all(k<0 for k in x))
        cnt["later_only"]+=int(all(k>0 for k in x))
        cnt["both_signs"]+=int(any(k<0 for k in x) and any(k>0 for k in x))
        cnt["mirrored_magnitude"]+=int(any(-k in x for k in x))
    return {"common_utc_seconds":float((hi-lo)/NS),"exact_support":dict(cnt),
            "nearest_unadjusted_separation_m":q(sep),"nearest_pair_count":len(sep)}

def audit(path,p):
    with zipfile.ZipFile(path) as z:
        a=[n for n in z.namelist() if n.startswith("phones/"+p+"/gnsslogger/") and n.endswith(".txt")]
        assert len(a)==1
        pin="reference/"+p+"/trajectory-gt.csv"
        motion="phones/"+p+"/sensorlogger/AccelerometerUncalibrated.csv"
        gt,g,at,b,cl=phone(z,a[0],motion)
        rt,r,qual=ref(z,pin)
        rows=screen(gt,g,at,b,rt,r)
        n={k:{"bytes":z.getinfo(k).file_size,"sha256":sha256(z.read(k)).hexdigest()} for k in (a[0],motion,pin)}
    return {"participant_code":p,"members":n,"native_fix":len(gt),"native_uncalaccel":len(at),
            "clock":cl,"reference":qual,"technical_screen":rows}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive");p.add_argument("participant")
    a=p.parse_args();print(json.dumps(audit(a.archive,a.participant),indent=2,allow_nan=False))
