"""One named TU Wien instrumented traversal: independent clock and mask gates only."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta, timezone
import json
from math import isfinite
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np

from pmsd.design import Grid, block, offsets
from pmsd.tampere import NS, brackets
from scripts.vienna_inventory import selected, url

A="dataset_forest_area/dataset_08"
PHONE=f"{A}/Google Pixel 9 Pro/gnss_log_2026_09_22_11_28_36.txt"
REF=f"{A}/RTK_points.txt"
# A release date is not a timestamp standard. CET literal and Vienna civil time
# are independently specified candidates, not optimized continuous shifts.
CLOCKS={"literal_CET_UTC_plus_1":timezone(timedelta(hours=1)),
        "Vienna_civil_local_time":ZoneInfo("Europe/Vienna")}

def gnsslogger(p):
    fields={}
    fixes=[]
    acc=[]
    counts=Counter()
    with p.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            name=row[0]
            tag=name.removeprefix("#").strip()
            if tag not in {"Fix","UncalAccel"}:
                continue
            if name.startswith("#"):
                fields[tag]={v:j for j,v in enumerate(row)}
                continue
            i=fields[tag]
            if tag=="Fix":
                provider=row[i["Provider"]].casefold()
                counts[provider]+=1
                if provider!="gps":
                    continue
                if row[i["MockLocation"]]!="0":
                    counts["mock_excluded"]+=1
                    continue
                lat=float(row[i["LatitudeDegrees"]]);lon=float(row[i["LongitudeDegrees"]])
                if not -90<lat<90 or not -180<lon<180:
                    counts["invalid_gps_excluded"]+=1
                    continue
                fixes.append((int(row[i["UnixTimeMillis"]])*10**6,int(row[i["elapsedRealtimeNanos"]])))
            else:
                axes=[float(row[i[f"UncalAccel{ax}Mps2"]]) for ax in "XYZ"]
                if not all(isfinite(x) for x in axes):
                    counts["invalid_acc_excluded"]+=1
                    continue
                acc.append((int(row[i["utcTimeMillis"]])*10**6,int(row[i["elapsedRealtimeNanos"]])))
    f=np.asarray(fixes,dtype=np.int64);a=np.asarray(acc,dtype=np.int64)
    if len(f)<100 or len(a)<100 or np.any(np.diff(f,axis=0)<=0) or np.any(np.diff(a[:,1])<=0):
        raise ValueError("insufficient or nonmonotonic monotonic-clock samples")
    delta=f[:,0]-f[:,1]
    anchor=np.sort(delta)[len(delta)//2]
    return f[:,0],a[:,1]+anchor,np.sort(a[:,0]),counts,delta-anchor


def rtk(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    t=[datetime.strptime(x["Date/Time"],"%d.%m.%Y %H:%M:%S") for x in rows]
    xy=np.array([[float(x[c].replace(",",".")) for c in ("Easting [m]","Northing [m]")] for x in rows])
    q=np.array([x["Point Role"].strip() for x in rows])
    if len(t)<100 or not np.isfinite(xy).all():
        raise ValueError("invalid reference table")
    return t,xy,q


def qualify_clock(g, local):
    matches={}
    for k,tz in CLOCKS.items():
        r=np.array([int(t.replace(tzinfo=tz).timestamp())*NS for t in local],dtype=np.int64)
        if np.any(np.diff(r)<=0):
            raise ValueError("reference timestamps not strictly increasing")
        g_in=np.count_nonzero((g>=r[0])&(g<=r[-1]))
        r_in=np.count_nonzero((r>=g[0])&(r<=g[-1]))
        matches[k]=(r,int(g_in),int(r_in))
    # Based on same named session in archive and matching overlapping time bounds.
    # Do not score or shift based on GNSS positions or model outcome.
    ok=[k for k,z in matches.items() if min(z[1:])>=100]
    return matches,ok[0] if len(ok)==1 else None


def windows(g,a,r,loc,quality,span,require_fixed,required_role="Fixed RTK",return_sign_ids=False):
    counts=Counter();ok=set();both=set()
    for s in range((int(span[0])//NS+31)*NS,int(span[1])-24*NS+1,24*NS):
        end=s+24*NS
        g1=Grid(s,end,NS)
        ix=[brackets(r,j,int(1.25*NS)) for j in (s,s+12*NS,end)]
        counts["attempted"]+=1
        if any(i is None for i in ix):
            counts["reference_bracket_unavailable"]+=1;continue
        if require_fixed and any(quality[q]!=required_role for b in ix for q in b):
            counts["code_reference_touch"]+=1;continue
        if np.linalg.norm(loc[ix[-1][0]]-loc[ix[0][0]])<2:
            counts["short_chord"]+=1;continue
        ids=np.array(g1.domain,dtype=np.int64)
        centers=s+ids*NS
        def counts_of(obs):
            return np.searchsorted(obs,centers+NS)-np.searchsorted(obs,centers)
        ga=counts_of(g);ab=counts_of(a)
        qi=g1.domain.index(g1.q)
        if not ga[qi] or not ab[qi]:
            counts["naturally_missing_target"]+=1;continue
        m={int(i):[()]*int(j) for i,j in zip(ids,ab)}
        off=offsets(g1,block(g1,10),m)
        if not off:
            counts["no_exact_positive_exchange"]+=1;continue
        counts["eligible"]+=1
        dual=any(k<0 for k in off) and any(k>0 for k in off)
        counts["both_signs"]+=dual
        ok.add(s)
        if dual:
            both.add(s)
    return (dict(counts),ok,both) if return_sign_ids else (dict(counts),ok)


def run(raw):
    g,imu,log,providers,anchor=gnsslogger(raw/PHONE)
    lt,xy,q=rtk(raw/REF)
    opts,key=qualify_clock(g,lt)
    out=dict(source=url("november"),scope="One rig traversal, no verified pedestrians or model calibration result",
        roles=dict(Counter(map(str,q))), RTK_rows=len(q),
        phone_gps_fixes=len(g), excluded_fused_fix_rows=int(providers.get("flp",0)),
        phone_uncal_acc_rows=len(imu), anchor_max_abs_residual_ms=float(np.max(np.abs(anchor))/1e6),
        notes="The archive pairs these streams by dataset_08. Selection uses timestamps exclusively; no adaptive clock fit to positions.",
        clock_candidates={k:dict(gps_inside_reference=z[1],reference_inside_gps=z[2]) for k,z in opts.items()},
        matched_clock=key,
        spatial_scope="RTK easting/northing used internally for chord-length gate; no phone-to-rover frame transformation validated",
        quality_scope="Fixed versus code RTK flag only, no validated midpoint-error bound or lever-arm correction")
    if key is not None:
        r=opts[key][0]
        span=(max(g[0],imu[0],r[0]),min(g[-1],imu[-1],r[-1]))
        for name,required in [("all_RTK_roles",False),("fixed_RTK_only",True)]:
            b,ids=windows(g,imu,r,xy,q,span,required)
            variants={}
            for label,ii in (("logger_utc",log),("event_minus_50ms",imu-50_000_000),("event_plus_50ms",imu+50_000_000)):
                rows,u=windows(g,ii,r,xy,q,span,required)
                variants[label]=dict(counts=rows,gain=len(u-ids),loss=len(ids-u))
            for shift in (-1,1):
                rows,u=windows(g,imu,r+shift*NS,xy,q,span,required)
                variants[f"reference_label_{shift:+d}s"]=dict(counts=rows,gain=len(u-ids),loss=len(ids-u))
            out[name]=dict(event_clock=b,clock_sensitivity=variants)
        d=np.linalg.norm(np.diff(xy,axis=0),axis=1)/(np.diff(r)/NS)
        out["reference_horizontal_step_speed_mps"]={str(p):float(np.percentile(d,p)) for p in (50,95,100)}
        out["recording_span_overlap_s"]=float((int(span[1])-int(span[0]))/NS)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    m=a.raw/"pilot_manifest.json"
    if a.download:
        j=selected("november",a.raw,[PHONE,REF],max_bytes=7*1024**2)
        m.write_text(json.dumps(j,indent=2)+"\n")
    x=run(a.raw)
    x["extraction"]=json.loads(m.read_text())
    a.out.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
