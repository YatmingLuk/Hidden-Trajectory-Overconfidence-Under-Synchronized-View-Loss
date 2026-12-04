"""Bounded read of the published Nantes IPIN 2022 reference members."""
import argparse
import csv
import hashlib
import json
from math import isfinite
from pathlib import Path

from pmsd.remote_zip import fetch_ranges

URL="https://zenodo.org/records/10497364/files/2022_IPIN_Competition_Track04.zip?download=1"
SIZE=417375774
ROOT="2022_IPIN_Competition_Track04/"
MEMBERS={
    ROOT+"03 Evaluation/GT/GroundTruth_AM_Long_Lat_60Hz.csv":
        "74c94c285fc9fa1e80ce2d16997c77f795594cf9ef6e5758a9b1302f81a8b8bd",
    ROOT+"03 Evaluation/GT/GroundTruth_PM_Long_Lat_60Hz.csv":
        "2ea6c1dede288c9a35d02d38c09749d3213a96e29b32f8e45e0c1f7e68407022",
    ROOT+"ZZ_README.txt":"9f03de041852192f650a25df932d882d385a3235a135a179cec7510a56867c77",
}


def describe(path):
    n=0
    with path.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f):
            if len(row)!=3 or not all(isfinite(float(v)) for v in row):
                raise ValueError("unexpected reference row schema")
            n+=1
    if not n:
        raise ValueError("empty reference file")
    return n


def audit(root,fetch):
    download=fetch_ranges(URL,SIZE,list(MEMBERS),root,max_bytes=12<<20,tail_bytes=65536) if fetch else None
    for n,h in MEMBERS.items():
        if hashlib.sha256((root/n).read_bytes()).hexdigest()!=h:
            raise ValueError("published member digest mismatch")
    rows={Path(n).name:describe(root/n) for n in MEMBERS if n.endswith("csv")}
    out=dict(scope="published reference availability only; not independently clock-validated, not a strict metro transfer",
             DOI="10.5281/zenodo.10497364",license="CC-BY-4.0",reference_rows=rows,scored_source_runs=2,
             verified_member_sha256=sorted(MEMBERS.values()), archive_size=SIZE)
    if download:
        out["byte_range_transfer_bytes"]=download["downloaded_bytes"]
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("private_cloud_scratch",type=Path)
    ap.add_argument("--verify-existing",action="store_true")
    args=ap.parse_args()
    print(json.dumps(audit(args.private_cloud_scratch,not args.verify_existing),sort_keys=True,indent=2))
