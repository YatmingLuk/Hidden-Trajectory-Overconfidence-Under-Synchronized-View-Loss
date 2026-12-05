"""Prospective F34 companion screen: largest trace per handset, no model scoring."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

import yaml
from scripts.pmsd_tju_calibration_admission import inspect

TOTAL = 4095161822
URL = "https://drive.usercontent.google.com/download?id=1sFQ2tn3P3tF2SfuA1Vkcy_ofJf8QZw3c&export=download&confirm=t"
TAIL = 262144
CAP = 330 * 1024**2
F34 = Path(__file__).resolve().parents[2]/"results/pmsd_tju_calibration_admission.json"


def get(url,start,stop,work):
    body,headers=work/"part",work/"headers"
    size=stop-start
    subprocess.run(["curl","-fsSL","--max-time","45","--retry","1",
                    "--max-filesize",str(size),"-D",str(headers),
                    "-H",f"Range: bytes={start}-{stop-1}",url,"-o",str(body)],check=True)
    assert f"content-range: bytes {start}-{stop-1}/{TOTAL}" in headers.read_text().lower()
    assert body.stat().st_size==size
    return body


def run(work, manifest=None):
    prior_doc=json.loads(F34.read_text())
    # Only public archive member identifiers are used to avoid F34 reuse.
    prior = {tuple(k.split("/")) for k in prior_doc["sample"]}
    tags, rows={},[]
    with tempfile.TemporaryDirectory(dir=work) as td:
        p=Path(td)
        fp=p/"archive.zip"
        tail=get(URL,TOTAL-TAIL,TOTAL,p).read_bytes()
        with fp.open("wb") as f:
            f.seek(TOTAL-TAIL)
            f.write(tail)
        with zipfile.ZipFile(fp) as z:
            info={i.filename:i for i in z.infolist()}
            hs=defaultdict(list)
            for i in info.values():
                if i.filename.endswith("/data.h5"):
                    _,model,session,_=i.filename.split("/")
                    if (model,session) not in prior:
                        hs[model].append(i)
            assert len(hs)==6
            picks=[max(v,key=lambda x:(x.compress_size,x.filename)) for _,v in sorted(hs.items())]
            both=[(q,info[q.filename.removesuffix("data.h5")+"info.yaml"]) for q in picks]
            offsets=sorted([i.header_offset for i in info.values()]+[z.start_dir])
            ends=dict(zip(offsets,offsets[1:]))
        planned=sum(ends[q.header_offset]-q.header_offset for bundle in both for q in bundle)
        assert planned<CAP,planned
        if manifest:
            manifest.write_text(json.dumps([a.filename for a,_ in both],indent=2)+"\n")
        for q,meta in both:
            for entry in (q,meta):
                start=entry.header_offset
                part=get(URL+f"&part_offset={start}",start,ends[start],p)
                with fp.open("r+b") as u, part.open("rb") as b:
                    u.seek(start)
                    shutil.copyfileobj(b,u)
                part.unlink()
            with zipfile.ZipFile(fp) as z:
                path=p/"trace.h5"
                with path.open("wb") as out, z.open(q) as data:
                    shutil.copyfileobj(data,out)
                person=yaml.safe_load(z.read(meta)).get("people")
            with path.open("rb") as data:
                digest=hashlib.file_digest(data,"sha256").hexdigest()
            a=inspect(path)
            path.unlink()
            model=q.filename.split("/")[1]
            tags[model]=person
            # No coordinates, participant tags, exact recording time, or per-row data.
            rows.append(dict(model=model,member_sha256=digest,
                acc_source_counts=a["acc"]["source_counts"],
                finite_native_inertial_rows=a["acc"]["sensor_finite_uncal_xyz"],
                support=a["matched_support_screen"]))
            print(model,rows[-1]["finite_native_inertial_rows"],rows[-1]["support"],flush=True)
            # Keep sparse range store bounded to one trace at a time.
            with fp.open("wb") as dst:
                dst.seek(TOTAL-TAIL)
                dst.write(tail)
    n=Counter()
    for r in rows:
        n.update(r["support"])
    return dict(archive_bytes=TOTAL, downloaded_members_and_tail_bytes=planned+TAIL,
         selection="Largest compressed previously uninspected H5 per handset; six handset strata; not population sampling",
         traces=rows, distinct_nonempty_participant_tags=len({str(v) for v in tags.values() if v}),
         missing_tag_count=sum(not v for v in tags.values()),window_totals=dict(n),
         scope="No P02 access, reference alignment not newly certified, no calibration, no model scores.")


if __name__=="__main__":
    pa=argparse.ArgumentParser(description=__doc__)
    for k in ("work","out"):
        pa.add_argument("--"+k,type=Path,required=True)
    pa.add_argument("--private-manifest",type=Path)
    args=pa.parse_args()
    args.out.write_text(json.dumps(run(args.work,args.private_manifest),indent=2,allow_nan=False)+"\n")
