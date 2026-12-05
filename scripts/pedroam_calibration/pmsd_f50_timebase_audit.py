"""Inspect session-vs-boot timebase provenance. Never read or output coordinates."""
import argparse, csv, hashlib, io, json, re, zipfile
from collections import Counter
from decimal import Decimal
from pathlib import Path
import numpy as np

NS=10**9
def utc_anchor(t,e):
    t=np.array(t,dtype=np.int64); e=np.array(e,dtype=np.int64)
    assert len(t)==len(e) and len(t)>1
    a=t-e; m=np.sort(a)[len(a)//2]; residual=a-m
    return int(m),{
        "rows":len(t),"nonincreasing_source_utc_steps":int(np.sum(np.diff(t)<=0)),
        "decreasing_elapsed_steps":int(np.sum(np.diff(e)<0)),
        "elapsed_min_seconds":float(np.min(e)/NS),
        "record_span_seconds":float((np.max(t)-np.min(t))/NS),
        "absolute_anchor_residual_p95_max_ms":(np.quantile(abs(residual),[.95,1])/10**6).tolist()}

def tab(z,name):
    return io.TextIOWrapper(z.open(name),encoding="utf-8-sig",newline="")

def sensor(z,name):
    t=[]; sec=[]
    with tab(z,name) as f:
        r=csv.DictReader(f); fields=list(r.fieldnames)
        for row in r:
            t.append(int(row["time"]))
            sec.append(int(Decimal(row["seconds_elapsed"])*NS))
    a,s=utc_anchor(t,sec)
    return a,t,s,[k for k in fields if re.search("time|second|boot|clock|mark",k,re.I)]

def gnss(z,name):
    headers={}; ts=[]; es=[]; gps_counter=Counter(); hdr_tokens=set()
    with tab(z,name) as f:
        for row in csv.reader(f):
            if not row: continue
            k=row[0].removeprefix("#").strip()
            if row[0].startswith("#") and k in ("Fix","Raw"):
                headers[k]={x:i for i,x in enumerate(row)}
            if row[0].startswith("#"):
                if len(row)>1: hdr_tokens.add(k)
                continue
            gps_counter[k]+=1
            if k=="Fix":
                h=headers[k]
                if row[h["Provider"]].lower()=="gps" and row[h["MockLocation"]]=="0":
                    ts.append(int(row[h["UnixTimeMillis"]])*10**6)
                    es.append(int(row[h["elapsedRealtimeNanos"]]))
    a,s=utc_anchor(ts,es)
    return a, int(min(ts)),s,{k:[x for x in fields if re.search("time|clock|bias|mark|discontinuity",x,re.I)] for k,fields in headers.items()},dict(gps_counter),{"declared":[x for x in ("UncalAccel","Accel","UncalGyro","Gyro") if x in hdr_tokens],"actual_rows":{k:gps_counter[k] for k in ("UncalAccel","Accel","UncalGyro","Gyro")}}

def digest(z,name):
    with z.open(name) as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def audit(path,p):
    with zipfile.ZipFile(path) as z:
        aroot=f"phones/{p}/"
        selected=[n for n in z.namelist() if n.startswith(aroot) and not n.endswith("/")]
        fix,= [n for n in selected if f"{aroot}gnsslogger/" in n and n.endswith(".txt")]
        acc=f"{aroot}sensorlogger/AccelerometerUncalibrated.csv"
        loc=f"{aroot}sensorlogger/Location.csv"
        candidates=[n[len(aroot):] for n in selected if re.search(r"meta|read.?me|sync|clock|marker|event|annotation|session|calib|info|config",n[len(aroot):],re.I)]
        inventory=[n[len(aroot):] for n in selected if n.startswith(f"{aroot}sensorlogger/")]
        ga,gfirst,g,gfields,gtypes,inertial_declarations=gnss(z,fix)
        aa,ta,accinfo,afields=sensor(z,acc)
        la,tl,locinfo,lfields=sensor(z,loc)
        metadata=f"{aroot}sensorlogger/Metadata.csv"
        with tab(z,metadata) as f:
            md=csv.DictReader(f)
            fields=list(md.fieldnames)
            r,=md
        # Only release aggregate differences and schema; no device identifiers.
        ms=int(r["recording epoch time"])
        assert 10**12<=ms<10**13
        return {"participant_code":p,"metadata_time_fields":[x for x in fields if "time" in x],
                "metadata_recording_epoch_minus_motion_start_ms": (ms*10**6-aa)/10**6,
                "gnss_inertial_header_and_actual_counts":inertial_declarations,"phone_metadata_candidate_names":sorted(candidates),
                "sensorlogger_inventory_names":sorted(inventory),
                "gnss_clock_fields":gfields,"gnss_numeric_record_kinds":gtypes,
                "sensorlogger_motion_clock_fields":afields,"sensorlogger_location_clock_fields":lfields,
                "gnss_gps_fix_boot_consistency":g,"sensorlogger_motion_session_consistency":accinfo,
                "sensorlogger_location_session_consistency":locinfo,
                "sensorlogger_location_minus_motion_start_ns":la-aa,
                "gnss_first_fix_minus_sensorlogger_start_seconds":(gfirst-aa)/NS,
                "actual_utc_overlap_seconds":max(0,min(max(ta),max(tl),gfirst+round(g["record_span_seconds"]*NS))-max(min(ta),min(tl),gfirst))/NS,
                "member_sha256":{"gnss_fix":digest(z,fix),"motion":digest(z,acc),"sensorlogger_location":digest(z,loc),"metadata":digest(z,metadata)}}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path); p.add_argument("participant")
    q=p.parse_args(); print(json.dumps(audit(q.archive,q.participant),indent=2,allow_nan=False))
