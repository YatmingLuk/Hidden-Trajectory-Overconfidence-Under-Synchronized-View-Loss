"""Describe availability of released observations; do not export coordinates."""
import argparse
from collections import Counter
from itertools import groupby
import json
from math import isfinite
from pathlib import Path
import numpy as np

S=1000
W=12000
LABEL_STEP=10
WALK,STILL,SUBWAY,NULL=2,1,8,0


def runs(path):
    last=None
    with path.open() as f:
        def parse():
            nonlocal last
            for line in f:
                t,m,*o=map(int,line.split())
                if len(o)!=6 or (last is not None and t-last!=LABEL_STEP):
                    raise ValueError("label cadence/schema changed")
                last=t
                yield t,m
        for mode,chunk in groupby(parse(),key=lambda x:x[1]):
            t,_=next(chunk)
            end=t
            for end,_ in chunk:
                pass
            yield t,end+LABEL_STEP,mode


def streams(root):
    tt={}
    for name in ("location","sat_callback","sat_positive"):
        tt[name]=set()
    with (root/"Hand_Location.txt").open() as f:
        for line in f:
            t,a,b,*v=line.split()
            acc,lat,lon,alt=map(float,v)
            if all(map(isfinite,(acc,lat,lon,alt))) and acc>=0 and -90<=lat<=90 and -180<=lon<=180 and (lat or lon):
                tt["location"].add(int(t))
    with (root/"Hand_GPS.txt").open() as f:
        for line in f:
            t,a,b,*v=line.split()
            if not v or (len(v)-1)%4 or int(v[-1])!=(len(v)-1)//4:
                raise ValueError("unknown satellite block width")
            tt["sat_callback"].add(int(t))
            if int(v[-1])>0:
                tt["sat_positive"].add(int(t))
    return {k:np.array(sorted(x),dtype=np.int64) for k,x in tt.items()}


def event(seq,i,sign,allow_unknown):
    a,b,mode=seq[i]
    anchor=a if sign<0 else b
    k=i+sign
    while 0<=k<len(seq):
        l,h,m=seq[k]
        if abs(anchor-(h if sign<0 else l))>120*S:
            return None
        if m==WALK:
            return anchor
        if m not in ({STILL,NULL} if allow_unknown else {STILL}):
            return None
        k+=sign
    return None


def control(seq,s,sign):
    candidates=[]
    subway=[(a,b) for a,b,m in seq if m==SUBWAY]
    for l,h,m in seq:
        if m!=WALK: continue
        p=max(l+W,s-600*S if sign<0 else s)
        q=min(h-W,s if sign<0 else s+600*S)
        if q<p: continue
        # Grid anchored to the walking interval (not to GPS arrival times).
        for t in range(p,q+1,S):
            if any(t+W+24*S>a and t-W-24*S<b for a,b in subway):
                continue
            candidates.append(t)
    return min(candidates,key=lambda x:(abs(x-s),x)) if candidates else None


def snapshot(t,center):
    l,u=center-W,center+W
    i,j=np.searchsorted(t,[l,u])
    z=np.searchsorted(t,center)
    if i==0 or j==len(t):
        return None
    # For an observation exactly at center, elapsed waiting at that instant
    # is zero; otherwise use the bracketing inter-arrival interval.
    gap=0 if t[z]==center else int(t[z]-t[z-1])
    return dict(inside_arrivals=int(j-i),centre_interarrival_s=gap/S)


def distribution(values):
    return None if not values else {k:float(x) for k,x in zip(("p50","p90","max"),np.percentile(values,[50,90,100]))}


def aggregate(wins,t):
    values=[z for s in wins if (z:=snapshot(t,s)) is not None]
    return dict(candidates=len(wins),bracketed=len(values),empty_24s=sum(v["inside_arrivals"]==0 for v in values),
                counts_24s=distribution([v["inside_arrivals"] for v in values]),
                center_interarrival_s=distribution([v["centre_interarrival_s"] for v in values]))


def occupancy(seq,mode,t):
    seconds=occupied=gap_count=0
    gaps=[]
    for a,b,m in seq:
        if m!=mode: continue
        start=np.arange((a+S-1)//S*S,(b-S)//S*S+1,S,dtype=np.int64)
        if len(start):
            start=start[(start>=t[0])&(start+S<=t[-1])]
            seconds+=len(start)
            occupied+=int(np.count_nonzero(np.searchsorted(t,start+S)>np.searchsorted(t,start)))
        sub=t[np.searchsorted(t,a):np.searchsorted(t,b)]
        v=np.diff(sub)/S
        gaps.extend(v.tolist())
        gap_count+=int(np.count_nonzero(v>=10))
    return dict(supported_full_seconds=seconds,seconds_with_arrival=occupied,
                within_run_gap_ge_10s=gap_count,within_run_interarrival_s=distribution(gaps))


def audit(root):
    seq=list(runs(root/"Label.txt"))
    t=streams(root)
    main=[(i,a,b) for i,(a,b,m) in enumerate(seq) if m==SUBWAY]
    events={}; sums={}
    for label,allow in (("strict",False),("with_unknown",True)):
        for word,side in (("entry",-1),("exit",1)):
            ev=[e for i,_,_ in main if (e:=event(seq,i,side,allow)) is not None]
            twins=[(e,c) for e in ev if (c:=control(seq,e,side)) is not None]
            k=label+"_"+word
            events[k]=len(ev)
            sums[k]={n:dict(all=aggregate(ev,x),with_control=aggregate([e for e,c in twins],x),
                            controls=aggregate([c for e,c in twins],x))
                     for n,x in t.items()}
    return dict(source="University of Sussex-Huawei Locomotion Dataset preview",
                scope="one participant-day; one handheld device; no native IMU uptime or ground truth claim",
                subway_runs=len(main),subway_label_duration_s=sum(b-a for _,a,b in main)/S,
                candidate_boundaries=events,matched_summaries=sums,
                activity_occupancy={lab:{n:occupancy(seq,m,x) for n,x in t.items()}
                                    for m,lab in ((WALK,"walk"),(SUBWAY,"subway"))},
                ranges=json.loads((root/"provenance.json").read_text()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args();a.output.write_text(json.dumps(audit(a.input),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
