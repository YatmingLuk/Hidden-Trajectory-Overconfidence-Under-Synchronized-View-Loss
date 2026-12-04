"""Auditing reported walking observation gaps with no path outputs."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from math import isfinite
from pathlib import Path
import zipfile

import numpy as np

EXPECTED="6b99cfd72b4917ac38464186d6b0ce1ad11a6c9da2709602993d2f5d2bbcee63"
DUR=(1000,6000,10000,24000)


def rows(z,member):
    with io.TextIOWrapper(z.open(member),encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)


def joint_windows(g,a,lo,hi):
    start=max(lo,g[0],a[0])+1
    end=min(hi,g[-1],a[-1])
    out={}
    for n in DUR:
        t=np.arange(start,end-n+1,n,dtype=np.int64)
        def empty(v):
            return np.searchsorted(v,t)==np.searchsorted(v,t+n)
        x,y=empty(g),empty(a)
        out[str(n)]={"windows":len(t),"joint_empty":int(np.sum(x&y)),
                     "only_location_empty":int(np.sum(x&~y)),
                     "only_acceleration_empty":int(np.sum(y&~x)),"both_present":int(np.sum(~x&~y))}
    return out


def intersections(g,a,lo,hi):
    """Disjoint open overlap of observed inter-arrival gaps, bounded study interval."""
    def gaps(t,minimum):
        return [(int(x),int(y)) for x,y in zip(t[:-1],t[1:]) if y-x>minimum]
    x,y=gaps(g,6000),gaps(a,50)
    j=0; spans=[]
    for l,h in x:
        while j<len(y) and y[j][1]<=l:
            j+=1
        k=j
        while k<len(y) and y[k][0]<h:
            b=max(l,y[k][0],lo);e=min(h,y[k][1],hi)
            if e-b>=1000:
                spans.append(e-b)
            k+=1
    return {"at_least_1s":len(spans),"at_least_6s":sum(v>=6000 for v in spans),"at_least_10s":sum(v>=10000 for v in spans),
            "at_least_24s":sum(v>=24000 for v in spans),"max_s":max(spans,default=0)/1000}


def per_stream(t,lo,hi,threshold):
    dif=np.diff(t)
    inside=(t[:-1]>=lo)&(t[1:]<=hi)
    d=dif[inside & (dif>threshold)]
    return dict(gaps=len(d),sum_interarrival_s=int(d.sum())/1000,max_interarrival_s=int(d.max(initial=0))/1000)


def stream(z,name,cols):
    t=[];invalid=0
    for row in rows(z,name):
        if not row.keys() >= {"ms",*cols}:
            raise ValueError("unrecognized exported signal columns")
        try:
            stamp=float(row["ms"])
            v=[float(row[k]) for k in cols]
        except (ValueError,TypeError):
            invalid+=1
            continue
        if not isfinite(stamp) or not all(map(isfinite,v)) or (cols[0]=="latitude" and
            (abs(v[0])>90 or abs(v[1])>180 or not(v[0] or v[1]))):
            invalid+=1
            continue
        t.append(int(round(stamp)))
    a=np.asarray(t,dtype=np.int64)
    stats=dict(invalid=invalid,reversal=int(np.sum(np.diff(a)<0)),duplicates=len(a)-len(set(t)))
    return np.unique(a),stats

AXES=("accelWithGX","accelWithGY","accelWithGZ")
GPS=("latitude","longitude")
APPS={"Timed Walk":"testStart","Malisa":"signalStart"}
README="57bc59f3196a897ee094fadb6f915d5013a5283a0e7d2cf3bcf35ab59a0a5c3e"


def bring_to_clock(g,mode,start):
    return g+start if mode=="testStart" else g


class InvalidEvent(ValueError):
    pass


def view(z,m):
    root=f"data/subject_{int(m['subject'])}/{m['testName']}/"
    ev=list(rows(z,root+"events.csv"))
    if len(ev)!=1:
        raise InvalidEvent("unexpected event count")
    zero,start,stop=(int(round(float(ev[0][k]))) for k in ("signalStart","testStart","testEnd"))
    if zero!=0 or not 0<=start<stop:
        raise InvalidEvent("unexpected event values")
    g,gs=stream(z,root+"positions.csv",GPS)
    a,ass=stream(z,root+"motion.csv",AXES)
    return start,stop,g,a,gs,ass


def audit(z):
    md=list(rows(z,"data/metadata_tracks.csv"))
    assert len(md)==203 and len({x["subject"] for x in md})==19
    assert len({(x["subject"],x["testName"]) for x in md})==len(md)
    rank=sorted(md,key=lambda x:(int(x["subject"]),int(x["testID"])))
    rejected=Counter(); candidates=Counter(); qc=Counter()
    summary={}
    align={}; npeople={}
    positive_people={}; byapp={}; concentrations={}; reference_counts={}
    for m in rank:
        label=m["smartphone app"]
        if m["hasMotion"].lower()!="true" or m["hasGNSS"].lower()!="true":
            rejected["source_says_one_or_both_views_missing"]+=1
            continue
        candidates[label]+=1
        if label not in APPS:
            rejected["unknown_logger"]+=1
            continue
        try:
            start,stop,g,a,gs,ass=view(z,m)
        except InvalidEvent:
            rejected["invalid_session_event_schema_or_bounds"]+=1
            continue
        qc.update({f"location_{k}":v for k,v in gs.items()})
        qc.update({f"acceleration_{k}":v for k,v in ass.items()})
        if min(len(g),len(a))<2:
            rejected["insufficient_finite_vectors"]+=1
            continue
        if gs["reversal"] or ass["reversal"]:
            rejected["timestamp_reversal"]+=1
            continue
        primary=APPS[label]
        other="signalStart" if primary=="testStart" else "testStart"
        gap={t:int(np.min(np.abs(bring_to_clock(g,t,start)-start))) for t in APPS.values()}
        # A fixed diagnostic of the timestamp of the recorded GNSS start
        # event, not an offset estimated from matching gaps.
        if gap[primary]>100 or a[0]>start+1000 or a[-1]<stop-1000:
            rejected["clock_event_gate"]+=1
            continue
        def nonuniform(v):
            return len(set(np.diff(v)))>1
        if not (nonuniform(g) and nonuniform(a)):
            rejected["uniform_or_unverifiable_export_cadence"]+=1
            continue
        align.setdefault(label,Counter()).update({
            "event_supported":1,"alternate_also_near_start":int(gap[other]<=100)})
        who=m["subject"]
        primary_g=bring_to_clock(g,primary,start)
        for k,g_t in (("primary",primary_g),("alternate_uncertified_sensitivity",bring_to_clock(g,other,start))):
            agg=summary.setdefault(k,{"windows":{},"joint_interarrival_spans":Counter(),"stream_gaps":{},"tracks":0})
            grp=byapp.setdefault(k,{}).setdefault(label,Counter())
            win=joint_windows(g_t,a,start,stop)
            if not win["1000"]["windows"]:
                if k=="primary":rejected["no_common_bracketing"]+=1
                continue
            if k=="primary":
                npeople.setdefault(label,set()).add(who)
                ref=reference_counts.setdefault(m["gt_type"],{"tracks":0,"people":set()})
                ref["tracks"]+=1
                ref["people"].add(who)
            agg["tracks"]+=1
            grp["tracks"]+=1
            for d,q in win.items():
                agg["windows"].setdefault(d,Counter()).update(q)
                grp[f"joint_empty_{d}ms"]+=q["joint_empty"]
                grp[f"windows_{d}ms"]+=q["windows"]
            for d,t,threshold in (("location",g_t,6000),("acceleration",a,50)):
                v=per_stream(t,start,stop,threshold)
                running=agg["stream_gaps"].setdefault(d,Counter())
                for f in ("gaps","sum_interarrival_s"):
                    running[f]+=v[f]
                running["max_interarrival_s"]=max(running["max_interarrival_s"],v["max_interarrival_s"])
            pools=intersections(g_t,a,start,stop)
            c=concentrations.setdefault(k,{}).setdefault(who,Counter())
            c["long_joint_spans"]+=pools["at_least_24s"]
            c["empty_24s"]+=win["24000"]["joint_empty"]
            c["denom_24s"]+=win["24000"]["windows"]
            d=agg["joint_interarrival_spans"]
            for f,v in pools.items():
                d[f]=max(d[f],v) if f=="max_s" else d[f]+v
            if pools["at_least_1s"]:
                grp["tracks_with_at_least_1s_joint_gap"]+=1
                positive_people.setdefault(k,set()).add(who)
    for k,v in summary.items():
        v["people_with_at_least_1s_joint_interarrival_overlap"]=len(positive_people.get(k,set()))
        v["by_application"]=byapp[k]
        c=list(concentrations.get(k,{}).values())
        v["concentration_24s"]=dict(people_with_empty_windows=sum(x["empty_24s"]>0 for x in c),
              people_with_long_spans=sum(x["long_joint_spans"]>0 for x in c),
              most_empty_windows_from_one_person=max((x["empty_24s"] for x in c),default=0),
              max_leave_one_person_out_rate=max(((v["windows"]["24000"]["joint_empty"]-x["empty_24s"])/
                  (v["windows"]["24000"]["windows"]-x["denom_24s"]) for x in c
                  if v["windows"]["24000"]["windows"]>x["denom_24s"]),default=None),
              min_leave_one_person_out_rate=min(((v["windows"]["24000"]["joint_empty"]-x["empty_24s"])/
                  (v["windows"]["24000"]["windows"]-x["denom_24s"]) for x in c
                  if v["windows"]["24000"]["windows"]>x["denom_24s"]),default=None))
    return dict(scope="Released timestamped observations from public walking tests; not hardware uptime or metro",
                archive_sha256=EXPECTED,readme_sha256=README,source_doi="10.5061/dryad.n2z34tn5q",license="CC0-1.0",
                tracks_in_source=len(md), people_in_source=19,
                source_lists_both=candidates,exclusions=rejected,validity_diagnostics=qc,
                clock_anchor_diagnostics=align,accepted_people=len(set().union(*npeople.values())),
                people_by_app={k:len(v) for k,v in npeople.items()},
                accepted_source_reference_types={k:{"tracks":v["tracks"],"people":len(v["people"])}
                                                 for k,v in reference_counts.items()},measurements=summary)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("readme",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    for path,h in ((a.data,EXPECTED),(a.readme,README)):
        with path.open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=h:
                raise ValueError("input digest differs")
    with zipfile.ZipFile(a.data) as z:
        d=audit(z)
    a.out.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
