"""N2 clock attribution and conditional GGA support, using only local selected members."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta, timezone
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET
import zlib

import numpy as np

from scripts.nantes_ppk_admission import REF, SENSOR_FILES, admission, horiz, nearest, parse_phone, ref_rows

LEAP = 18000
GPS_START = 315964800000
WEEK = 604800000
G = "{http://www.topografix.com/GPX/1/1}"


def documented_gga(gga,gpx):
    """Alternate hypothesis only; do not alter the original N1 result."""
    root=ET.fromstring(gpx)
    for e in root.iter(G+"time"):
        t=datetime.fromisoformat(re.sub(r"T ([0-9]:)",r"T0\1",e.text))
        if t.utcoffset()!=timedelta(0) or t.year!=2024:
            raise ValueError("not the documented GPS offset period")
        e.text=(t-timedelta(milliseconds=LEAP)).isoformat(timespec="milliseconds")
    return ref_rows(gga,ET.tostring(root,encoding="utf-8"))


def hardware(p):
    diffs={}
    with p.open(encoding="utf-8-sig") as f:
        for r in csv.reader(f):
            if not r or r[0]!="Raw":
                continue
            try:
                utc, t, fb=int(r[1]),int(r[2]),int(r[5])
                if not r[6]:
                    continue
                bias=Decimal(r[6])
                if not bias.is_finite() or fb>=0:
                    continue
                delta=float(Decimal(t-fb-(utc-GPS_START)*1000000)-bias)/1000000
                key=(int(r[10]),t)
            except (ValueError,IndexError,InvalidOperation):
                continue
            diffs.setdefault(key,[]).append(delta)
    d=np.array([np.median(x) for x in diffs.values()])
    p95=float(np.quantile(np.abs(d-LEAP),.95)) if len(d) else None
    noc=float(np.median(np.abs(d))) if len(d) else None
    ok=len(d)>=30 and p95<=1000 and noc>=17000
    return dict(epochs=len(d), p95_utc_residual_ms=round(p95,3) if p95 is not None else None,
                unconverted_median_ms=round(noc,3) if noc is not None else None, passes=ok)


def rx_packets(b):
    i=0
    while (i:=b.find(b"\xaa\x44\x12",i))!=-1:
        if i+28>len(b):
            return
        h=b[i+3]
        kind=struct.unpack_from("<H",b,i+4)[0]
        m=struct.unpack_from("<H",b,i+8)[0]
        end=i+h+m
        if h!=28 or end+4>len(b):
            i+=1
            continue
        k=struct.unpack_from("<I",b,end)[0]
        if zlib.crc32(b[i:end],0xffffffff)^0xffffffff != k:
            i+=1
            continue
        week,tow=struct.unpack_from("<HI",b,i+14)
        yield kind,b[i+13],GPS_START+week*WEEK+tow,b[i+h:end]
        i=end+4


def rinex(p):
    dates=[]; gps=False
    with p.open(encoding="ascii") as f:
        for l in f:
            if l[60:].strip()=="TIME OF FIRST OBS":
                gps=l[:60].split()[-1]=="GPS"
            if l[60:].strip()=="END OF HEADER":
                break
        if not gps:
            return np.array([],dtype="int64")
        for l in f:
            if l.startswith(">"):
                d=l[1:].split()
                if d[6] not in ("0","1"):
                    continue
                t=datetime(*(int(x) for x in d[:5]),tzinfo=timezone.utc)
                dates.append(int(t.timestamp()*1000)+int(Decimal(d[5])*1000))
    return np.unique(dates)


def audit(root):
    def local(f):
        return (root/f.replace("/","_")).read_bytes()
    raw=root/"clock"
    r_t,r_p,ref=documented_gga(local(REF+".gga"),local(REF+".gpx"))
    if len(r_t)<2:
        raise ValueError("reference missing after conversion")
    rs=[rinex(x) for x in sorted(raw.glob("*.24O"))]
    union=np.unique(np.concatenate(rs))
    rx=Counter(); time_offsets=Counter(); live_xy=[]
    for p in sorted(raw.glob("*.LOG")):
        curr=[]
        for kind,q,t,body in rx_packets(p.read_bytes()):
            rx[kind]+=1
            if kind==101 and len(body)>=44 and struct.unpack_from("<I",body,40)[0]==1:
                time_offsets[round(struct.unpack_from("<d",body,20)[0],5)]+=1
            if kind==42 and len(body)>=72 and q>=160 and struct.unpack_from("<I",body)[0]==0:
                lat,lon=struct.unpack_from("<dd",body,8)
                age=struct.unpack_from("<f",body,60)[0]
                if abs(lat)<=90 and abs(lon)<=180 and 0<=age<=.25:
                    curr.append((t-LEAP,lat,lon))
        if curr:
            live_xy.append(np.asarray(curr))
    align=[]
    for v in live_xy:
        lt=v[:,0].astype("int64")
        r0,d0=nearest(r_t,lt); r1,d1=nearest(r_t+LEAP,lt)
        keep=(d0<=250)&(d1<=250)
        if keep.any():
            e0=horiz(v[keep,1:],r_p[r0[keep]]);e1=horiz(v[keep,1:],r_p[r1[keep]])
            align.append(dict(paired_live_rows=int(keep.sum()),candidate_median_m=round(float(np.median(e0)),3),
                              unconverted_median_m=round(float(np.median(e1)),3)))
    project=ET.parse(raw/"PPK_expe_AG.proj")
    match=sorted({a.attrib.get("cmd","").upper() for a in project.iter()
                if re.search(r"UTC|LEAP|GPX|GGA|TIME_SYSTEM",a.attrib.get("cmd","").upper())})
    phones=[]; totals={"gga_utc_conditional":Counter(),"unconverted_gpx_control":Counter()}
    passed_acq=Counter()
    for i, fs in SENSOR_FILES.items():
        h=hardware(raw/(f"A{i}_Raw.csv"))
        g,xy,_=parse_phone(local(fs[0]),True); a,_,_=parse_phone(local(fs[1]),False)
        checks={}
        for label,t in (("gga_utc_conditional",r_t),("unconverted_gpx_control",r_t+LEAP)):
            if not h["passes"]:
                checks[label]={"gate":"phone_hardware_clock"}
                continue
            gate,d=admission(g,xy,a,t,r_p)
            checks[label]={"gate":gate,**d}
            if gate=="eligible":
                passed_acq[label]+=1
            totals[label].update({k:v for k,v in d.items()
                if k.startswith(("disjoint","center","exact","paired","nominal"))})
        phones.append({"hardware_clock":h,**checks})
    return dict(reference=ref,reference_clock_status="GGA UTC conditional on published format; no original per-export setting attested",
                raw_receiver=dict(crc_valid_message_ids=rx, valid_time_log_reported_utc_offset_seconds=time_offsets,
                                  dated_gps_rinex_files=sum(bool(len(x)) for x in rs),
                                  distinct_rinex_gps_epochs=len(union),
                                  gpx_epochs_exactly_on_rover_gps_grid=int(np.isin(r_t+LEAP,union).sum()),
                                  gga_epochs_without_gps_offset_exactly_on_rover_gps_grid=int(np.isin(r_t,union).sum()),
                                  project_clock_setting_keys=match,
                                  paired_live_position_time_diagnostic=sorted(align,key=str)),
                phone_checks=sorted(phones,key=lambda v:json.dumps(v,sort_keys=True)),
                accepted_recordings=passed_acq,window_counts=totals,maximum_independent_walkers=1,
                study_scope="clock and mask-support qualification only; not a metro transfer or PMSD hypothesis outcome")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_data",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    result=audit(a.private_data)
    a.out.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
