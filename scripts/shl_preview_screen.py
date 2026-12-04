"""Bounded census of the six original User2/User3 preview days."""
import argparse
from collections import Counter
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import tempfile
import zipfile

from scripts.shl_availability import SUBWAY, event, control, runs, snapshot, streams
from scripts.shl_selected_ranges import PREFIX, URL, TAIL

ARCHIVES={2:2498178215,3:2281498329}
CAP=12_000_000


def fetch_range(url,size,a,b):
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        suffix=f"-{b-a}" if b==size else f"{a}-{b-1}"
        subprocess.run(["curl","-fsSL","--max-time","75","--max-filesize",str(b-a),
                        "-D",str(tmp/"headers"),"-r",suffix,url,"-o",str(tmp/"body")],check=True)
        if not re.search(rf"(?im)^content-range: bytes {a}-{b-1}/{size}$",(tmp/"headers").read_text()):
            raise ValueError("range verification failed")
        payload=(tmp/"body").read_bytes()
        if len(payload)!=b-a:
            raise ValueError("range length mismatch")
        return a,payload


def do_part(part,root):
    size=ARCHIVES[part]
    url=URL.replace("part3.zip",f"part{part}.zip")
    download=0
    seen={}
    with tempfile.TemporaryFile() as fp, ThreadPoolExecutor(max_workers=5) as pool:
        def fetch(ranges):
            nonlocal download
            download+=sum(b-a for a,b in ranges)
            if download>CAP:
                raise ValueError("per-part range budget exceeded")
            for a,data in pool.map(lambda u:fetch_range(url,size,*u),ranges):
                fp.seek(a)
                fp.write(data)
            fp.flush()
        fetch([(size-TAIL,size)])
        with zipfile.ZipFile(fp) as z:
            meta={v.filename:v for v in z.infolist()}
            offsets=sorted({v.header_offset for v in meta.values()}|{z.start_dir})
        labels=sorted(n for n in meta if re.fullmatch(re.escape(PREFIX)+rf"User{part}/[0-9]{{6}}/Label\.txt",n))
        if len(labels)!=3:
            raise ValueError("expected three distinct label dates in each part")
        def extract(names):
            rr=[]
            for n in names:
                v=meta[n]
                a=v.header_offset
                b=min(x for x in offsets if x>a)
                if not 0<v.file_size<=150_000_000 or not v.compress_size<=b-a<=v.compress_size+65536:
                    raise ValueError("member has unexpected structure")
                rr.append((a,b))
            fetch(rr)
            with zipfile.ZipFile(fp) as z:
                for n in names:
                    relative=Path(n).relative_to(PREFIX)
                    dest=root/relative
                    dest.parent.mkdir(parents=True,exist_ok=True)
                    data=z.read(n)
                    dest.write_bytes(data)
                    seen[str(relative)]=dict(sha256=sha256(data).hexdigest(),crc32=f"{meta[n].CRC:08x}")
        extract(labels)
        days={}
        needed=[]
        for n in labels:
            day=Path(n).parent.name
            seq=list(runs(root/Path(n).relative_to(PREFIX)))
            report,boundaries=screen(seq)
            days[day]=(report,boundaries)
            if any(boundaries.values()):
                needed.extend(str(Path(n).parent/m) for m in ("Hand_Location.txt","Hand_GPS.txt"))
        extract(needed)
        for day,(report,boundaries) in days.items():
            if any(boundaries.values()):
                ts=streams(root/f"User{part}"/day)
                report["streams"]={group:{n:metrics(pairs,x) for n,x in ts.items()} for group,pairs in boundaries.items()}
        return dict(part=part,downloaded_bytes=download,member_checks=seen,days={k:r for k,(r,b) in days.items()})


def screen(seq):
    sub=[i for i,(_,_,x) in enumerate(seq) if x==SUBWAY]
    out={}
    for name,relaxed in (("strict",False),("incl_unknown",True)):
        for label,sign in (("entry",-1),("exit",1)):
            ends=[t for i in sub if (t:=event(seq,i,sign,relaxed)) is not None]
            out[name+"_"+label]=[(t,control(seq,t,sign)) for t in ends]
    out["incl_unknown_combined"]=out["incl_unknown_entry"]+out["incl_unknown_exit"]
    return {"subway_label_runs":len(sub),"counts":{k:len(v) for k,v in out.items()},
            "boundary_adjacent_coarse_labels":{"before":dict(Counter(seq[i-1][2] for i in sub if i>0)),
            "after":dict(Counter(seq[i+1][2] for i in sub if i+1<len(seq)))}},out


def metrics(pairs,t):
    out=Counter()
    gaps=[]
    distinct_empty_gaps=set()
    out.update({k:0 for k in ("event_candidates","event_bracketed","event_empty_24s","matched_bracketed","event_empty_matched","control_empty_matched","event_and_control_in_same_empty_gap","empty_event_only","empty_control_only")})
    gap_id=lambda q: bisect_left(t,q)
    for a,b in pairs:
        out["event_candidates"]+=1
        x=snapshot(t,a)
        if x is not None:
            out["event_bracketed"]+=1
            out["event_empty_24s"]+=x["inside_arrivals"]==0
            gaps.append(x["centre_interarrival_s"])
            if not x["inside_arrivals"]:
                distinct_empty_gaps.add(gap_id(a))
        y=snapshot(t,b) if b is not None else None
        if x is not None and y is not None:
            out["matched_bracketed"]+=1
            out["event_empty_matched"]+=x["inside_arrivals"]==0
            out["control_empty_matched"]+=y["inside_arrivals"]==0
            empty_x,empty_y=not x["inside_arrivals"],not y["inside_arrivals"]
            out["event_and_control_in_same_empty_gap"]+=empty_x and empty_y and gap_id(a)==gap_id(b)
            out["empty_event_only"]+=empty_x and not empty_y
            out["empty_control_only"]+=empty_y and not empty_x
    out["distinct_empty_event_gaps"]=len(distinct_empty_gaps)
    return dict(counts=dict(out),centre_gap_range_s=[min(gaps),max(gaps)] if gaps else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.raw.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        z=list(pool.map(lambda i:do_part(i,a.raw),ARCHIVES))
    summary={k:sum(d["counts"][k] for r in z for d in r["days"].values())
             for k in ("strict_entry","strict_exit","incl_unknown_entry","incl_unknown_exit")}
    result=dict(scope="Six original preview participant-days; not native IMU, transfer or midpoint truth",parts=z,
                aggregate_qualifying_boundaries=summary)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
