"""Two preselected, separate cold-season TU Wien survey-rig source checks."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
import re

import numpy as np

from pmsd.tampere import NS
from scripts.vienna_inventory import selected, url
from scripts.vienna_pilot import gnsslogger, windows

CASES={"11":("16_12_2025","2025_12_16_14_09_42"),"27":("15_01_2026","2026_01_15_12_02_48")}
LOCAL=timezone(timedelta(hours=1))
PHASE="GNSSPhaseMeasuredRTK"
CODE="GNSSCodeMeasuredRTK"
NAV="Navigated"
LIMIT_CQ2D=.10

def pathnames(n):
    day,stamp=CASES[n]
    base=f"collected_data/{day}/dataset_{n}/"
    return [base+f"description{n}.txt",base+f"rover_trajectory_data/dataset_{n}_trajectory.txt",
            base+f"Pixel_7pro/gnss_log_{stamp}.txt"]


def read_ref(p):
    with p.open(newline="",encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    expected={"Point Role","Easting","Northing","Date/Time","CQ 2D"}
    if not rows or not expected.issubset(rows[0]):
        raise ValueError("unknown reference header")
    t=[];pos=[];quality=[];cq=[]
    for x in rows:
        # Never split on arbitrary whitespace, due to mixed column widths
        # and the spaced date/time field.
        time=datetime.strptime(x["Date/Time"].strip(),"%d.%m.%Y %H:%M:%S")
        if time.utcoffset() is not None or time.month not in (12,1):
            raise ValueError("not one of the winter CET dates")
        t.append(int(time.replace(tzinfo=LOCAL).timestamp())*NS)
        pos.append([float(x[c].replace(",",".")) for c in ("Easting","Northing")])
        v=x["Point Role"].strip()
        if v not in {PHASE,CODE,NAV}:
            raise ValueError("unread or unidentified reference solution role")
        quality.append(v)
        cq.append(float(x["CQ 2D"].replace(",",".")))
    t=np.array(t,dtype=np.int64); pos=np.array(pos); cq=np.array(cq)
    if len(t)<100 or np.any(np.diff(t)<=0) or not np.isfinite(pos).all() or not np.isfinite(cq).all() or np.any(cq<0):
        raise ValueError("bad trajectory or reference quality records")
    return t,pos,np.array(quality),cq


def run_one(root,n,paths=None):
    desc,ref,phone=[root/x for x in (pathnames(n) if paths is None else paths)]
    desc_data=desc.read_text()
    times=re.search(r"^UTC:\s*(.+)$",desc_data,re.MULTILINE)
    if not times or "measurement type: kinematic" not in desc_data:
        raise ValueError("preselected source lacks independent kinematic/UTC declaration")
    anchor=int(datetime.fromisoformat(times[1].strip()).replace(tzinfo=timezone.utc).timestamp())*NS
    g,a,log,counts,phone_res=gnsslogger(phone)
    if abs(g[0]-anchor)>120*NS:
        raise ValueError("published RINEX UTC start is inconsistent with phone")
    r,x,q,c=read_ref(ref)
    if np.sum((r>=g[0])&(r<=g[-1]))<100:
        raise ValueError("insufficient phone/RTK overlap under declared winter CET")
    span=(max(g[0],a[0],r[0]),min(g[-1],a[-1],r[-1]))
    report=dict(gps_fixes=len(g),uncal_acc_rows=len(a),excluded_fused_fixes=int(counts.get("flp",0)),
                phone_max_abs_event_anchor_residual_ms=float(np.max(np.abs(phone_res))/1e6),
                phone_fix_minus_description_time_s=float((int(g[0])-anchor)/NS),
                rtk_rows=len(r), overlap_s=float((int(span[1])-int(span[0]))/NS),
                role_counts=dict(Counter(map(str,q))),
                cq2d_reported_by_role={y:[float(np.median(c[q==y])),float(np.percentile(c[q==y],95))]
                                       for y in (PHASE,CODE,NAV) if np.any(q==y)})
    qt=np.where((q==PHASE)&(c<=LIMIT_CQ2D),PHASE,"excluded_CQ_or_code")
    qa=np.where(np.isin(q,[PHASE,CODE]),PHASE,"excluded_navigation")
    for name,sel in [("phase_or_code_RTK",qa),("phase_only",q),("phase_and_reported_CQ2D_le_0p10m",qt)]:
        outcomes={}
        base,ids=windows(g,a,r,x,sel,span,True,required_role=PHASE)
        for label,rr,ii in [("reference_minus_1s",r-NS,a),("reference_plus_1s",r+NS,a),("logged_phone_utc",r,log)]:
            t,ii=windows(g,ii,rr,x,sel,span,True,required_role=PHASE)
            outcomes[label]=dict(counts=t,gained=len(ii-ids),lost=len(ids-ii))
        for v in [base]+[o["counts"] for o in outcomes.values()]:
            if "code_reference_touch" in v:
                v["reference_gate_touch"]=v.pop("code_reference_touch")
        report[name]=dict(primary=base,sensitivity=outcomes)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    m=a.raw/"extraction.json"
    if a.download:
        j=selected("april",a.raw,[k for n in CASES for k in pathnames(n)],max_bytes=14*1024**2)
        m.write_text(json.dumps(j,indent=2)+"\n")
    out=dict(source=url("april"),license="CC-BY-4.0",quality_gates={
             "primary":"Vendor GNSSPhaseMeasuredRTK matched at start/mid/end, no interpolation across gaps >1.25s",
             "reported_cq2d_m_limit":LIMIT_CQ2D,
             "scope":"Reference reported quality, not independently verified accuracy or integer-ambiguity status"},
             scope="Two kinematic rig sessions on separate dates, no documented person identity or model score",
             sessions={n:run_one(a.raw,n) for n in CASES},extraction=json.loads(m.read_text()))
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
