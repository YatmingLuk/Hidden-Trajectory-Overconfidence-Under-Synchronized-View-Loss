"""Aggregate Nantes phone/independent GNSS reference admission, no model scores."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
from decimal import Decimal
from functools import reduce
import hashlib
import io
import json
import re
from operator import xor
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from pmsd.design import Grid, block, offsets
from scripts.nantes_range import Archive

PREFIX = "Android_GNSS_Dataset_Nantes/dataset/"
REF = "S1/Novatel_reference_for_A7_to_A10/PPK_expe_AG"
SENSOR_FILES = {i: [f"S1/A{i}/GP7/{f}" for f in ("Fix.csv","ACC_UNCAL.csv")] for i in (7,8,9,10)}
TOL = 250
DAY = 86400000


class ReferenceDisagreement(ValueError):
    pass


def tod_ms(s):
    if len(s) < 6 or not s[:6].isdigit() or (len(s)>6 and s[6]!="."):
        raise ValueError("bad NMEA timestamp")
    h,m,sec = int(s[:2]), int(s[2:4]), Decimal(s[4:])
    if not (0 <= h <24 and 0 <= m <60 and 0 <= sec <60):
        raise ValueError("bad NMEA time fields")
    return (h*3600+m*60)*1000+int(sec*1000)


def geo(a,b):
    d=int(float(a)//100)
    v=d+(float(a)-100*d)/60
    return -v if b in ("W","S") else v


def horiz(a,b):
    """Spherical metre error for a short-range gross check."""
    x,y=np.radians(a),np.radians(b)
    dl=(y-x)/2
    v=np.sin(dl[:,0])**2 + np.cos(x[:,0])*np.cos(y[:,0])*np.sin(dl[:,1])**2
    return 12742000*np.arcsin(np.sqrt(np.clip(v,0,1)))


def ref_rows(gga,gpx):
    counts=Counter()
    g=[]
    for l in gga.decode("ascii").splitlines():
        head,chk=(l.rsplit("*",1)+[""])[0:2]
        if not head.startswith("$") or not chk or reduce(xor,map(ord,head[1:]),0)!=int(chk,16):
            counts["checksum_rejected"]+=1
            continue
        f=head.split(",")
        if f[0] not in ("$GPGGA","$GNGGA") or f[6]!="4":
            counts["not_fixed_solution"]+=1
            continue
        if f[3] not in ("N","S") or f[5] not in ("E","W"):
            raise ValueError("invalid NMEA coordinates")
        g.append((tod_ms(f[1]),geo(f[2],f[3]),geo(f[4],f[5])))
    xml=ET.fromstring(gpx)
    ns={"g":"http://www.topografix.com/GPX/1/1"}
    p=[]
    for e in xml.findall(".//g:trkpt",ns):
        stamp=e.findtext("g:time",namespaces=ns)
        fixed,n=re.subn(r"(T) ([0-9]:)",r"\g<1>0\g<2>",stamp)
        counts["space_padded_gpx_hour_rows"]+=n
        dt=datetime.fromisoformat(fixed)
        if dt.utcoffset()!=timezone.utc.utcoffset(dt):
            raise ValueError("missing GPX UTC")
        p.append((round(dt.timestamp()*1000),float(e.attrib["lat"]),float(e.attrib["lon"])))
    if len(p)<2 or len(g)<2:
        raise ValueError("empty reference")
    g=np.asarray(g); p=np.asarray(p)
    times=p[:,0].astype("int64")
    if np.any(np.diff(times)<=0) or np.any(np.diff(g[:,0])<=0) or len(set(times//DAY))!=1:
        raise ValueError("reference not strict within one UTC day")
    if len(g)!=len(p) or not np.isfinite(g).all() or not np.isfinite(p).all():
        raise ValueError("GGA/GPX reference count or finite mismatch")
    gap=g[:,0]-(times%DAY)
    counts["export_time_max_abs_delta_ms"]=int(np.max(np.abs(gap)))
    counts["export_position_max_delta_m"]=round(float(horiz(g[:,1:],p[:,1:]).max()),6)
    counts["export_time_delta_unique_ms"]={int(k):int(v) for k,v in zip(*np.unique(gap,return_counts=True))}
    if counts["export_time_max_abs_delta_ms"]>1 or counts["export_position_max_delta_m"]>0.1:
        raise ReferenceDisagreement(counts)
    counts["fixed_rows"]=len(p)
    return times,g[:,1:],counts


def parse_phone(raw,fix):
    vals=[]; bad=0
    for row in csv.reader(io.StringIO(raw.decode("utf-8-sig"))):
        if not row or (fix and (row[:2] != ["Fix","GPS"])):
            continue
        if not fix and row[0]!="ACC_UNCAL":
            raise ValueError("unexpected acceleration row")
        try:
            utc,boot=int(row[8 if fix else 1]),int(row[11 if fix else 2])
            v=[float(x) for x in (row[2:4] if fix else row[3:6])]
            if len(v)!=(2 if fix else 3) or not np.isfinite(v).all() or utc<=0 or boot<0:
                raise ValueError("nonfinite or missing clock")
            if fix and (abs(v[0])>90 or abs(v[1])>180 or (v[0]==v[1]==0)):
                raise ValueError("invalid position")
        except (ValueError, IndexError):
            bad+=1
            continue
        vals.append((utc,boot,*v))
    if len(vals)<2:
        raise ValueError("insufficient valid mobile rows")
    t=np.array([(r[0],r[1]) for r in vals],dtype="int64")
    v=np.array([r[2:] for r in vals])
    if np.any(np.diff(t[:,1])<=0) or np.any(np.diff(t[:,0])<0):
        raise ValueError("non-monotone mobile clock")
    return t,v,bad


def nearest(reference,q):
    right=np.searchsorted(reference,q)
    lo=np.maximum(right-1,0); hi=np.minimum(right,len(reference)-1)
    ix=np.where(np.abs(reference[hi]-q)<np.abs(reference[lo]-q),hi,lo)
    return ix,np.abs(reference[ix]-q)


def admission(gt,g_xy,a_t,r_t,r_xy):
    moffset=a_t[:,0]-a_t[:,1]//1_000_000
    goffset=gt[:,0]-gt[:,1]//1_000_000
    # Verify time mapping, but retain the native UTC timestamps as-is.
    m=int(np.median(goffset))
    pp=max(float(np.percentile(np.abs(o-m),95)) for o in (goffset,moffset))
    g,a=gt[:,0],a_t[:,0]
    check={"phone_clock_p95_ms":round(pp,3)}
    if pp>250:
        return "phone_clock",check
    start=max(g[0],a[0],r_t[0])
    end=min(g[-1],a[-1],r_t[-1])
    check["overlap_seconds"]=max(0,int(end-start))/1000
    if end-start<54000:
        return "too_short_absolute_overlap",check
    cal=(g>=start)&(g<start+30000)
    ix,dist=nearest(r_t,g[cal])
    good=dist<=TOL
    check["startup_matched_fixes"]=int(good.sum())
    if sum(good)<10:
        return "startup_match_count",check
    err=float(np.median(horiz(g_xy[cal][good],r_xy[ix[good]])))
    check["startup_median_m"]=round(err,4)
    if err>15:
        return "startup_gross_position",check
    begin=((start+30000+999)//1000)*1000
    return "eligible",dict(check,**window_counts(begin,end,g,a,r_t))


def window_counts(begin,end,g,a,r_t):
    s=Counter()
    for t in range(begin,end-23999,24000):
        s["disjoint_24s"]+=1
        grid=Grid(t,t+24000,1000)
        counts=lambda v:np.diff(np.searchsorted(v,t+np.arange(1,24)*1000))
        ga,aa=counts(g),counts(a)
        if not ga[grid.q-1] or not aa[grid.q-1]:
            continue
        s["center_original_both"]+=1
        bycell={i:range(n) for i,n in zip(grid.domain,aa)}
        legal=offsets(grid,block(grid,10),bycell)
        if not legal:
            continue
        s["exact_budget"]+=1
        nominal_times=t+np.array((0,12000,24000))
        ok={shift:bool(np.all(nearest(r_t,nominal_times+shift)[1]<=TOL))
            for shift in (-1000,0,1000)}
        for k,v in ok.items():
            s[f"paired_ref_shift_{k}_ms"]+=int(v)
        s["paired_ref_all_three"]+=int(all(ok.values()))
        if ok[0]:
            s["nominal_earlier"]+=int(min(legal)<0)
            s["nominal_later"]+=int(max(legal)>0)
            s["nominal_both_signs"]+=int(min(legal)<0<max(legal))
            s["nominal_offsets"]+=len(legal)
    return s


def run(get):
    gga,gpx=(get(REF+ext) for ext in (".gga",".gpx"))
    try:
        t,pos,ref=ref_rows(gga,gpx)
    except ReferenceDisagreement as e:
        return dict(scope="no model or metro result",
                    predeclared_acquisitions=len(SENSOR_FILES), recorded_walkers_max=1,
                    status="blocked_on_GPX_GGA_consistency", reference=e.args[0])
    gates=Counter()
    diagnostics=[]
    s=Counter()
    for pair in SENSOR_FILES.values():
        try:
            gt,gxy,bad_g=parse_phone(get(pair[0]),True)
            at,_,bad_a=parse_phone(get(pair[1]),False)
        except ValueError as e:
            gates["phone_input_rejected"]+=1
            diagnostics.append({"failure":str(e)})
            continue
        gate,checks=admission(gt,gxy,at,t,pos)
        gates[gate]+=1
        meta=("phone_clock_p95_ms","overlap_seconds","startup_matched_fixes","startup_median_m")
        diagnostics.append({"gate":gate,"invalid_fix_rows":bad_g,"invalid_accel_rows":bad_a,
                            **{k:checks[k] for k in meta if k in checks}})
        s.update({k:v for k,v in checks.items() if k not in meta})
    # Sort without trial labels; each is a measured technical diagnostic only.
    diagnostics=sorted(diagnostics,key=lambda x:json.dumps(x,sort_keys=True))
    return dict(scope="one-walker open-sky reference and mask-support gate, not a metro or model result",
                eligible_window_counts=s,gates=gates,predeclared_acquisitions=len(SENSOR_FILES),
                recorded_walkers_max=1,reference=ref,technical_diagnostics=diagnostics)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scratch",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--read-existing-private-copy", action="store_true")
    a=p.parse_args()
    manifest={}
    if not a.read_existing_private_copy:
        arc=Archive(a.scratch/"nantes.sparse.zip")
    def get(f):
        b=((a.scratch/f.replace("/","_")).read_bytes() if a.read_existing_private_copy
           else arc.read(PREFIX+f,28*1024**2))
        manifest[f]=hashlib.sha256(b).hexdigest()
        return b
    result=run(get)
    result["selected_member_digests_sorted"]=sorted(manifest.values())
    a.out.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
