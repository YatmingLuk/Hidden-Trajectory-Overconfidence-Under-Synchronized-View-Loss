"""Outcome-blind support of Vi-Fi raw inputs using the authors' released clock corrections."""
from pathlib import Path
from zoneinfo import ZoneInfo
from datetime import datetime
from decimal import Decimal
import csv,json,sys
import numpy as np
ROOT=Path(sys.argv[1]).resolve()
sys.path[:0]=[str(ROOT),str(ROOT/"scripts/pedroam_calibration/f134_pilot_a")]
import pilot_a as A
p=Path("sidecars")
rec=json.loads((p/"private_index.json").read_text())
by_name={Path(x["path"]).name:x["file"] for x in rec}
off={k:round(float(v)*1e6) for k,v in (s.split(": ") for s in (p/by_name["time_offsets.txt"]).read_text().splitlines())}
range_text=(p/by_name["valid_frame_range.txt"]).read_text().strip().split(", ")
def ns(d,z):return round(datetime.fromisoformat(d).replace(tzinfo=ZoneInfo(z)).timestamp()*1e6)*1000
def native(f,k):
    e=int(Decimal(f)*time_units[k])
    return e
time_units={"GPS":1000000,"ACCEL":1000000}
# Captured encoded 3D detections; only the integer frame and blob indices, not coordinates.
# Frame-name to subject binding comes from the separate author correspondence sidecar.
with (p/by_name["zedBox_3d_gnd_match.txt"]).open() as f:
    cams={n:[] for n in off}
    for r in csv.reader(f):
        if not r or not r[0].endswith(".png"):continue
        for subj in set(r[2::2])&off.keys():
            cams[subj].append(r[0][:-4])
weights=ROOT/"results/pedroam_calibration/F134_lock_summary.json"
assert A.digest(weights)=="582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a"
fit=json.loads(weights.read_text())["fit"]
res=[]
for x in rec:
    name=Path(x["path"]).name
    if not(name.endswith(".csv") and "IMU" in Path(x["path"]).parts):continue
    subj=name.split("_")[1]
    with (p/x["file"]).open() as f:
        rows=list(csv.reader(f))
    G=sorted((native(r[0],"GPS")+off[subj],float(r[2]),float(r[3])) for r in rows if len(r)>3 and r[1]=="GPS")
    I=sorted((native(r[0],"ACCEL")+off[subj],*[float(v) for v in r[2:5]]) for r in rows if len(r)>4 and r[1]=="ACCEL")
    g=np.array([r[0] for r in G],np.int64);ll=np.array([r[1:] for r in G])
    assert np.max(np.abs(ll[:,0]))<=90 and np.max(np.abs(ll[:,1]))<=180
    a=np.array([r[0] for r in I],np.int64);acc=np.array([r[1:] for r in I])
    pg,_=A.common_enu(np.column_stack((ll,np.zeros(len(ll)))),np.empty((0,3)))
    options={}
    for z in ("America/New_York","UTC"):
        start,end=[ns(t,z) for t in range_text]
        times=sorted({ns(t,z) for t in cams[subj]})
        options[z]=np.array([t for t in times if max(start,int(g[0]),int(a[0]))<=t<=min(end,int(g[-1]),int(a[-1]))],np.int64)
    rt=options["America/New_York"]
    assert len(rt)>0 and not len(options["UTC"])
    A.arrays=lambda _:(g,pg,a,acc,ll)
    A.rtk_meta=lambda *_:(rt,np.ones(len(rt),bool),{})
    rr, cnt,_=A.held_rows(".",fit)
    ctx=[sum(r["sign"]==1 and r["context"]==c for r in rr) for c in (0,1)]
    near=[min(abs(rt-r["s"]-12*A.NS))/1e6 for r in rr if r["sign"]==1]
    res.append(dict(input_sha256=x["sha256"],offset_ms=off[subj]//10**6,
        native_gps=len(g),native_accel=len(a),release_camera_time_rows=len(cams[subj]),
        frame_rows_in_common_support=len(rt),utc_interpretation_common_support=len(options["UTC"]),
        camera_nearest_query_max_ms=max(near) if near else None,
        temporal_only_context_counts=ctx,status="not scoreable: world camera pose and time error bound unresolved",
        frozen_screen_counts=cnt))
A.dump(res,Path("timing_summary.json"))
for x in res:print(x)
