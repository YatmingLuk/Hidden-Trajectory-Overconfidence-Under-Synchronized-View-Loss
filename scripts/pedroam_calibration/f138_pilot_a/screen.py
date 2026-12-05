"""Archive metadata and frozen outcome-blind Pilot A support."""
import collections, csv, hashlib, io, json, math, re, sys, tarfile
import tempfile
from pathlib import Path, PurePosixPath
from zipfile import ZipFile
import numpy as np
import pilot_a as A

ARCHIVE_MD5 = "5436ed4db6b21d10347bd4c10158ea9e"
CAM_SHA = "cf022e37597a6805bf73b909ad87dcdb43dd4423518e0538dfe1c11c67772ff3"
FIT = "582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a"
SCOPE = "25aa3d7c4ed5e3c7d8ccc87452f974d7f2512f203af644b64bddb5f39b0ea592"

def sha(p, algorithm):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()

def camera(path):
    assert sha(path, "sha256") == CAM_SHA
    with tarfile.open(path, "r:gz") as t:
        fs = [x for x in t if x.isfile()]
        counts = dict(collections.Counter(PurePosixPath(x.name).suffix for x in fs))
        readme = t.extractfile("ubicomp13/README.txt").read().decode("utf-8")
        schema = "accelerometer, gyroscope and magnetometer" in readme
        assert schema, "release README schema differs"
        data = [x for x in fs if x.name.endswith((".dat", ".out"))]
        ids = {re.search(r"^p\d+\.\d+", PurePosixPath(x.name).name).group() for x in data}
    return dict(sha256=CAM_SHA, counts=counts, distinct_run_codes=len(ids),
                phone_position_input_in_release_schema=False,
                separate_position_target_in_release_schema=False)

def speed_data(path):
    out=[]
    with open(path, newline="", encoding="utf-8-sig") as f:
        for row in csv.reader(f):
            if row and row[0].strip() == "# Fix":
                cols={k:i for i,k in enumerate(row)}
            if row and row[0]=="Fix" and row[cols["Provider"]].casefold()=="gps" and row[cols["MockLocation"]]=="0":
                try:
                    t=int(row[cols["UnixTimeMillis"]])*1000000
                    speed=float(row[cols["SpeedMps"]]); accuracy=float(row[cols["SpeedAccuracyMps"]])
                except ValueError:
                    continue
                if math.isfinite(speed) and speed>=0 and math.isfinite(accuracy) and accuracy>=0:
                    out.append((t,speed,accuracy))
    return out

def screen(archive,weights):
    assert sha(archive,"md5")==ARCHIVE_MD5
    assert A.digest(weights)==FIT and A.digest(Path(__file__).with_name("scope.txt"))==SCOPE
    fit=json.loads(Path(weights).read_text())["fit"]
    out={}
    items=[
        ("forest10","dataset_forest_area","10","Google Pixel 9 Pro","RTK_points.txt"),
        ("forest14","dataset_forest_area","14","Google Pixel 9 Pro","RTK_points.txt"),
        ("backpack02","dataset_backpack","02","9pro","RTK.txt"),
        ("backpack03","dataset_backpack","03","7pro","RTK.txt"),
        ("height15","dataset_top_bottom_comparison","15","9pro_TOP","../RTK.txt"),
        ("height16","dataset_top_bottom_comparison","16","9pro_BOTTOM","../RTK.txt")]
    with ZipFile(archive) as z, tempfile.TemporaryDirectory() as d:
        root=Path(d)
        for ident,group,num,device,ref in items:
            group_path=f"{group}/dataset_{num}"
            [phone]=[p for p in z.namelist() if p.startswith(f"{group_path}/{device}/gnss_log_") and p.endswith(".txt")]
            ref=f"{group}/RTK.txt" if ref.startswith("../") else f"{group_path}/{ref}"
            raw=z.read(ref)
            enc="utf-16" if raw.startswith((b"\xff\xfe",b"\xfe\xff")) else "utf-8-sig"
            # Dedicated derivative contains only time/quality. Blank numeric
            # reference fields are not materialized or passed to the model.
            fieldnames=["Date/Time","Point Role"]
            with io.TextIOWrapper(io.BytesIO(raw), encoding=enc, newline="") as f:
                read=csv.DictReader(f,delimiter="\t")
                meta=[{k:v[k] for k in fieldnames} for v in read]
            A.PHONE="phone.txt";A.REF="ref_time_quality_only.txt"
            (root/A.PHONE).write_bytes(z.read(phone))
            with (root/A.REF).open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=fieldnames,delimiter="\t");w.writeheader();w.writerows(meta)
            report=dict(phone=phone,phone_sha256=A.digest(root/A.PHONE),reference=ref,
                        reference_member_sha256=hashlib.sha256(raw).hexdigest(),reference_encoding=enc)
            try:
                rows,counts,header=A.held_rows(root,fit)
            except (ValueError,AssertionError,KeyError,IndexError) as e:
                report["screen_error"]=f"{type(e).__name__}: {e}"
                out[ident]=report
                continue
            by=collections.Counter(r["context"] for r in rows if r["sign"]==1)
            vel=speed_data(root/A.PHONE)
            desc={}
            for c in (0,1):
                summaries=[]
                for r in rows:
                    if r["sign"]!=1 or r["context"]!=c:continue
                    v=[q[1:] for q in vel if r["s"]<=q[0]<r["s"]+24*A.NS]
                    if v:summaries.append(np.median(v,axis=0).tolist())
                desc[c]=dict(windows_with_native_speed=len(summaries),
                            median_window_speed_mps=float(np.median(summaries,axis=0)[0]) if summaries else None,
                            median_window_reported_speed_uncertainty_mps=float(np.median(summaries,axis=0)[1]) if summaries else None)
            report.update(counts=counts,metadata=header,support=[by[0],by[1]],
                          frozen_floor_met=min(by[0],by[1])>=5,native_speed_context=desc)
            out[ident]=report
    return dict(archive_md5=ARCHIVE_MD5,lock_sha256=FIT,scope_sha256=SCOPE,
                reference_coordinates_parsed=False,outcome_scores_computed=False,candidates=out)

if __name__=="__main__":
    _, cam_zip, wien_zip, weights, dest=sys.argv
    A.dump(dict(cambridge=camera(cam_zip),vienna=screen(wien_zip,weights)),dest)
