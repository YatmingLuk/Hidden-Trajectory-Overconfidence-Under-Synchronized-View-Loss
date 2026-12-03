"""Bounded official TU Wien archive audit; these are not passenger data."""
import argparse
import hashlib
import json
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from pmsd.remote_zip import fetch_ranges

RECORDS={
    "april":("y6gxm-6mg51","collected_data.zip",650971340),
    "november":("0g1we-dm372","datasets.zip",423569796),
}
BASE="https://researchdata.tuwien.at/api/records/"
TAIL=524288
NOV_NOTES=[f"dataset_{d}/readme_{f}.txt" for d,f in (
    ("bike","bike"),("forest_area","forest"),
    ("top_bottom_comparison","top_bottom"),("backpack","backpack"))]

def url(rec):
    id,f,_=RECORDS[rec]
    return f"{BASE}{id}/files/{f}/content"


def inventory(rec):
    _,_,size=RECORDS[rec]
    lo=size-TAIL
    q=urllib.request.Request(url(rec),headers={"Range":f"bytes={lo}-{size-1}","Accept-Encoding":"identity"})
    with urllib.request.urlopen(q,timeout=25) as r:
        if r.status!=206 or r.headers.get("Content-Range")!=f"bytes {lo}-{size-1}/{size}":
            raise ValueError("range refused: did not read archive body")
        b=r.read(TAIL+1)
    if len(b)!=TAIL:
        raise ValueError("tail size mismatch")
    with tempfile.TemporaryFile() as fd:
        fd.seek(lo);fd.write(b);fd.flush()
        with zipfile.ZipFile(fd) as z:
            ns=[dict(name=m.filename,cbytes=m.compress_size,bytes=m.file_size) for m in z.infolist() if not m.is_dir()]
    return dict(source=url(rec),archive_bytes=size,tail_bytes=TAIL,tail_sha256=hashlib.sha256(b).hexdigest(),members=ns)


def selected(rec,out,members,max_bytes=16*1024**2):
    return fetch_ranges(url(rec),RECORDS[rec][2],members,out,max_bytes=max_bytes,tail_bytes=TAIL)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",choices=RECORDS,required=True)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--notes",action="store_true")
    a=p.parse_args()
    inv=inventory(a.record)
    a.raw.mkdir(parents=True,exist_ok=True)
    (a.raw/"zip_inventory.json").write_text(json.dumps(inv,indent=2)+"\n")
    if not a.notes:
        return
    if a.record=="november":
        ns=NOV_NOTES
    else:
        # One deterministic documentation sample per published recording date;
        # uninspected experiment files are not categorized.
        first={}
        for n in sorted(x["name"] for x in inv["members"]):
            if Path(n).name.startswith("description"):
                first.setdefault(n.split("/")[1],n)
        ns=list(first.values())
    r=selected(a.record,a.raw,ns,max_bytes=2*1024**2)
    (a.raw/"notes_manifest.json").write_text(json.dumps(r,indent=2)+"\n")
    print(a.record,len(inv["members"]),len(ns),r["downloaded_bytes"],flush=True)

if __name__=="__main__":
    main()
