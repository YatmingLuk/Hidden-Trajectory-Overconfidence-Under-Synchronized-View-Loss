"""Count the released THÖR-MAGNI sensors and audit one disclosed timing map.

Raw media, trajectories, names, absolute times and run keys are never emitted.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import zipfile

import scripts.nantes_range as range_io

URL="https://zenodo.org/records/13865754/files/THOR_MAGNI.zip"
SIZE=22259767649
INDEX="a3524ce5d49c89443a764f7af7fa552f3c60bbdcf442a137ad9e0f3af730d97e"
TAKE=re.compile(r"(\d{6})_SC(\d+[AB]?)_R?(\d+)",re.I)


def take(s):
    m=TAKE.search(s)
    return tuple(x.upper() for x in m.groups()) if m else None


def header_and_frames(raw):
    meta={}
    f=io.StringIO(raw.decode("utf-8-sig"))
    for _,l in zip(range(80),f):
        r=next(csv.reader([l]))
        if not r:
            continue
        if r[0].strip()=="Frame":
            hdr=r
            break
        meta[r[0].strip()]=r[1:]
    else:
        raise ValueError("scenario CSV frame header unavailable")
    columns=sum(bool(re.search(r"accelerometer",x,re.I)) for x in hdr)
    centroid=sum(bool(re.search(r"centroid",x,re.I)) for x in hdr)
    frames=[]
    for r in csv.reader(f):
        if r and r[0].strip().isdigit():
            frames.append(int(r[0]))
    if len(frames)<2 or any(a>=b for a,b in itertools.pairwise(frames)):
        raise ValueError("non-monotone scenario frames")
    return set(frames),dict(declared_qtm_frames=int(meta["N_FRAMES_QTM"][0]),
        parsed_reference_frame_rows=len(frames),accelerometer_columns_in_merged_table=columns,
        centroid_columns_in_merged_table=centroid)


def clock_map(sync,names,frames):
    rows=list(csv.DictReader(io.StringIO(sync.decode("utf-8-sig"))))
    t=[Decimal(r["pcd_epoch_time"]) for r in rows]
    f=[int(r["qtm_frame"]) for r in rows]
    if len(t)<2 or any(a>=b for a,b in itertools.pairwise(t)) or any(a>=b for a,b in itertools.pairwise(f)):
        raise ValueError("unexpected nonmonotone timestamps/frames")
    names=[Decimal(Path(n).stem) for n in names]
    drift=[abs((x-t[0])-Decimal(y-f[0])/100) for x,y in zip(t,f)]
    return dict(rows=len(t), exact_pcd_name_matches=len(set(t)&set(names)),
        unique_pcd_epochs=len(set(names)), rows_with_scenario_frame=sum(y in frames for y in f),
        relative_span_seconds=round(float(t[-1]-t[0]),5),
        max_elapsed_difference_at_declared_100hz_seconds=round(float(max(drift)),6))


def cloud(raw):
    f=io.BytesIO(raw)
    meta={}
    for _ in range(32):
        l=f.readline().decode("ascii").split()
        if not l or l[0].startswith("#"):
            continue
        meta[l[0]]=l[1:]
        if l[0]=="DATA":
            break
    if meta.get("DATA")!=["ascii"] or meta.get("FIELDS",[])[:3]!=["x","y","z"]:
        raise ValueError("unexpected point-cloud schema")
    width,height,points=(int(meta[k][0]) for k in ("WIDTH","HEIGHT","POINTS"))
    if points!=width*height or sum(bool(l.strip()) for l in f)!=points:
        raise ValueError("point-cloud rows do not match header")
    return dict(width=width,height=height,declared_and_counted_points=points)


def audit(a,loader=None):
    names=list(a.members)
    root=lambda n: n.split("/")[1]
    c=Counter((root(n),Path(n).suffix.lower()) for n in names)
    scenario=[n for n in names if root(n).lower()=="csvs_scenarios" and n.endswith(".csv")]
    keys={take(n) for n in scenario}
    if None in keys or len(keys)!=len(scenario):
        raise ValueError("ambiguous scenario identity")
    laser=[n for n in names if Path(n).suffix.lower()==".pcd"]
    groups={str(Path(n).parent) for n in laser}
    if len(groups)!=1:
        raise ValueError("PCD take census differs")
    sync,=[n for n in names if root(n).lower()=="lidar_sample" and n.endswith(".csv")]
    lk=take(sync)
    joint,=[n for n in scenario if take(n)==lk]
    wearable,=[n for n in names if Path(n).name=="synch_info.csv"]
    load=a.read if loader is None else loader
    s=load(sync,1<<20)
    frame,ref=header_and_frames(load(joint,80<<20))
    details=clock_map(s,laser,frame)
    pcl=cloud(load(sorted(laser)[0],16<<20))
    wm=list(csv.DictReader(io.StringIO(load(wearable,1<<20).decode("utf-8-sig"))))
    wear_overlap=sum(take(x["File-ID"])==lk for x in wm)
    view_types=Counter()
    for n in names:
        if Path(n).suffix.lower()!=".mp4":
            continue
        f=Path(n).name.lower()
        v="wearable" if f.startswith(("tobii","pupil")) else "other_or_unknown"
        view_types[v]+=1
        if take(n)==lk:
            view_types["same_take_"+v]+=1
    return dict(
        scope="public archive and timing support only; no model score, no metro inference",
        zip64_central_directory_sha256=INDEX,
        files=len(names),scenario_csvs=len(scenario),physical_scenario_days=len({k[0] for k in keys}),
        public_point_cloud_frames=len(laser),public_lidar_take_count=len(groups),
        public_lidar_day_count=1,archived_raw_wearable_tsv_count=sum(v for (k,e),v in c.items() if k=="TSVs_RAWET" and e==".tsv"),
        wearable_anchor_records_in_lidar_take=wear_overlap,video_inventory=view_types,
        reference=ref,synchronization=details,checked_point_cloud=pcl,
        safe_decision="not_admitted_no_public_robot_camera_and_synchronized_lidar_only_one_take")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_cloud_scratch",type=Path)
    p.add_argument("aggregate_output",type=Path)
    args=p.parse_args()
    range_io.URL,range_io.SIZE,range_io.LIMIT=URL,SIZE,200<<20
    a=range_io.Archive(args.private_cloud_scratch/"thor.sparse.zip")
    if a.hashes.get("central_directory_sha256")!=INDEX:
        raise ValueError("source central directory changed")
    result=audit(a)
    result["member_sha256_sorted"]=sorted(b for k,b in a.hashes.items() if k!="central_directory_sha256")
    result["bounded_download_bytes"]=a.spent
    args.aggregate_output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
