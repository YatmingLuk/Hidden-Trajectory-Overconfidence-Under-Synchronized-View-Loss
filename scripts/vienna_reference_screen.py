"""Inventory processed TU Wien tables before touching new phone logs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import re

import numpy as np

from pmsd.tampere import NS, brackets
from scripts.vienna_inventory import inventory, selected, url
from scripts.vienna_winter import PHASE, LIMIT_CQ2D, read_ref

ROOT_PATTERN=re.compile(r"^(collected_data/(\d{2}_\d{2}_\d{4})/dataset_(\d{2}))/")
DATE_BUDGET=1408*1024
MIN_STABLE=4
MIN_RATE=.5

def cases(members):
    ix=defaultdict(dict)
    for row in members:
        name=row["name"]
        g=ROOT_PATTERN.match(name)
        if not g:
            continue
        base,day,num=g.groups()
        ds=ix[num]
        if "date" in ds and ds["date"]!=day:
            raise ValueError("dataset number reused on different days")
        ds["date"]=day
        if name==f"{base}/description{num}.txt":
            ds["desc"]=name
        elif name==f"{base}/rover_trajectory_data/dataset_{num}_trajectory.txt":
            ds["ref"]=name
        elif name.startswith(f"{base}/Pixel_7pro/gnss_log_") and name.endswith(".txt"):
            if "phone" in ds:
                raise ValueError("multiple candidate Pixel streams")
            ds["phone"]=name
            ds["phone_compressed"]=row["cbytes"]
    return dict(ix)

def bounds_and_roles(t,xy,q,c):
    s0=(int(t[0])//NS+31)*NS
    starts=range(s0,int(t[-1])-24*NS+1,24*NS)
    stable=[]; main=[]
    def get(start,d):
        pos=[]
        for q_t in (start,start+12*NS,start+24*NS):
            ix=brackets(t,q_t-d*NS,int(1.25*NS))
            if ix is None or any(q[i]!=PHASE or c[i]>LIMIT_CQ2D for i in ix):
                return None
            i,j=ix
            a=xy[i] if i==j else xy[i]+(xy[j]-xy[i])*((q_t-d*NS-t[i])/(t[j]-t[i]))
            pos.append(a)
        return np.linalg.norm(pos[2]-pos[0])
    for s in starts:
        d=get(s,0)
        if d is None or d<2.:
            continue
        main.append(s)
        variants=[get(s,sh) for sh in (-1,1)]
        if all(z is not None and z>=2. for z in variants):
            stable.append(s)
    return dict(attempted=len(starts),phase_cq_geometry=len(main),
                stable_pm1s=len(stable),stable_fraction=len(stable)/len(starts) if len(starts) else 0.)


def case_report(raw,n,ds):
    if not {"desc","ref"}.issubset(ds):
        return dict(status="missing_processed_reference_or_description")
    desc,ref=raw/ds["desc"],raw/ds["ref"]
    if not desc.is_file() or not ref.is_file():
        return dict(status="range_fetch_incomplete")
    d=desc.read_text()
    m=re.search(r"^UTC:\s*(.+)$",d,re.MULTILINE)
    motion=re.search(r"^measurement type:\s*(\w+)",d,re.MULTILINE | re.I)
    if not motion or motion[1].casefold()!="kinematic":
        return dict(status="not_kinematic")
    if not m:
        return dict(status="missing_documented_UTC")
    try:
        anchor=int(datetime.fromisoformat(m[1].strip()).replace(tzinfo=timezone.utc).timestamp())*NS
        t,xy,q,c=read_ref(ref)
    except (ValueError,TypeError,KeyError) as e:
        return dict(status="unqualified_reference_schema",error_type=type(e).__name__)
    if abs(t[0]-anchor)>120*NS:
        return dict(status="reference_time_inconsistent_with_UTC_description")
    x=bounds_and_roles(t,xy,q,c)
    ok=x["stable_pm1s"]>=MIN_STABLE and x["stable_fraction"]>=MIN_RATE
    return dict(status="reference_candidate" if ok else "insufficient_stable_reference",**x,
                phase_rows=int(np.sum(q==PHASE)),reference_rows=len(t),
                new_phone_candidate=bool("phone" in ds and n not in {"11","27"}))


def extract(inv,raw,cs):
    days=defaultdict(list)
    for x in cs.values():
        if {"desc","ref"}.issubset(x):
            days[x["date"]].extend([x["desc"],x["ref"]])
    if inv["tail_bytes"]+len(days)*DATE_BUDGET>6*1024**2:
        raise ValueError("scope exceeds fixed archive-range budget")
    def task(item):
        day,files=item
        try:
            result=selected("april",raw,files,max_bytes=DATE_BUDGET)
        except (ValueError, OSError) as e:
            return day,dict(status="incomplete",error_type=type(e).__name__)
        return day,dict(status="complete",**result)
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(task,sorted(days.items())))


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--raw",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    a.add_argument("--download",action="store_true")
    p=a.parse_args()
    p.raw.mkdir(parents=True,exist_ok=True)
    meta=p.raw/"screen_inventory.json"
    if p.download:
        inv=inventory("april")
        cs=cases(inv["members"])
        runs=extract(inv,p.raw,cs)
        meta.write_text(json.dumps(dict(inventory=inv,cases=cs,runs=runs),indent=2)+"\n")
    box=json.loads(meta.read_text())
    cs=box["cases"]
    data={n:dict(date=r["date"],**case_report(p.raw,n,r)) for n,r in sorted(cs.items())}
    eligible=sorted((n for n,x in data.items() if x["status"]=="reference_candidate" and x["new_phone_candidate"] and cs[n]["phone_compressed"]<11*1024**2),
                    key=lambda n:(-data[n]["stable_pm1s"],-data[n]["stable_fraction"],int(n)))
    out=dict(source=url("april"),license="CC-BY-4.0",
             scope="Reference-only candidate screen before any additional phone log",
             range_checks=dict(zip_tail_sha256=box["inventory"]["tail_sha256"],notes_and_reference=box["runs"]),
             candidate_threshold=dict(min_stable=MIN_STABLE,min_fraction=MIN_RATE),
             cases=data,chosen_phone_candidate=eligible[0] if eligible else None)
    p.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
