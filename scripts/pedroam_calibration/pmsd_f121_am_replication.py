"""F121: descriptive AM replication using the F120 lock; no fitting or calibration."""
import argparse,csv,hashlib,json,zipfile
from decimal import Decimal
from pathlib import Path
import numpy as np
from pmsd.tampere import NS,xy
from scripts.pmsd_pedroam_clock_crosscheck import load as clock
from scripts.pmsd_pedroam_calibration_support import phone,ref,text
from scripts.pedroam_calibration import pmsd_f120_am2_prospective as f120
from scripts.pedroam_calibration.pmsd_f116_whole_walk import qrows,subset,anchor_record
PERSON="P04"
SESSION="0423-AM-2026"
AM_ARCHIVE="66abcb7f4917a9d8ec71c227ddee01e33c90329b5a2658342f449e74220d6ff4"
BASE_LOCK="ea3a90daac601e44a5eeaaf48572f78dd4454d7068e084b759990e5b26ae05d9"
IMU=f"phones/{PERSON}/sensorlogger/AccelerometerUncalibrated.csv"
LOC=f"phones/{PERSON}/sensorlogger/Location.csv"
GT=f"reference/{PERSON}/trajectory-gt.csv"
SHIFTS=(-NS//4,0,NS//4)

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def dump(d,path):
    path.write_text(json.dumps(d,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
def inspect(path,coords):
    with zipfile.ZipFile(path) as z:
        gps,=[v for v in z.namelist() if v.startswith(f"phones/{PERSON}/gnsslogger/") and v.endswith(".txt")]
        assert gps=="phones/P04/gnsslogger/gnss_log_2026_04_23_12_13_30.txt"
        g,ll,a,_,_=phone(z,gps,IMU)
        with text(z,gps) as f:t,ll2,q=qrows(f)
        assert np.array_equal(t,g) and np.array_equal(ll,ll2)
        with text(z,GT) as f:
            pairs=[(int(Decimal(z0["observation_utc_seconds"])*NS),z0["gt_valid"].lower() in {"1","1.0","true"})
                   for z0 in csv.DictReader(f)]
        assert all(j[0]>i[0] for i,j in zip(pairs,pairs[1:]))
        r=np.array([t for t,good in pairs if good],dtype=np.int64)
        pe=xy(ll,ll[0])
        ids,cnt=subset(g,pe,a,r,np.ones(len(r),bool),q,lambda lo:(int(lo)//NS+31)*NS)
        meta=dict(within_ref_timestamp_rows=len(r),ref_all_rows=len(pairs),phone_gps_rows=len(g),imu_rows=len(a),
            members_sha256={n:hashlib.file_digest(z.open(n),"sha256").hexdigest() for n in (gps,IMU,LOC,GT)})
        if not coords:return ids,cnt,meta,None
        rt,llref,report=ref(z,GT);assert np.array_equal(r,rt)
        rp=xy(llref,ll[0])
    return ids,cnt,meta,(g,pe,q,r,rp,np.ones(len(r),bool),report)
def clean_scope(meta):
    # Verify exact morning acquisition, not the previous afternoon archive.
    pref=[m for m in meta["members_sha256"] if "/gnsslogger/" in m]
    assert len(pref)==1
    assert pref[0]=="phones/P04/gnsslogger/gnss_log_2026_04_23_12_13_30.txt"
def freeze(a):
    assert sha(a.base)==BASE_LOCK and sha(a.archive)==AM_ARCHIVE
    p=json.loads(a.base.read_text())
    assert sha(Path(f120.__file__))==p["code_sha"]
    ids,cnt,meta,_=inspect(a.archive,False)
    clean_scope(meta)
    c=clock(a.archive,PERSON,"flp",8)
    fit=c["unfiltered_cross_app_time_differences"]
    clock_pass=bool(fit and fit["n"]>=100 and fit["absolute_ms_p95_max"][1]<=5)
    r=dict(session=SESSION,tracked_participant=PERSON,
           scope="same-study different natural handheld walk/participant/date; F120 frozen model; descriptive only",
           role_scope="P04 afternoon was source-side exploratory in F116-F120, not in F120/F121 training or calibration; same PedROAM campaign is not external city replication",
           fit=p["fit_vienna_ids"],calibration=p["calibration_vienna_id"],
           base_lock_sha256=BASE_LOCK,new_code_sha256=sha(Path(__file__)),scorer_code_sha256=p["code_sha"],
           archive_sha256=sha(a.archive),clock_witness_pass=clock_pass,clock_flp_samefix=fit,
           location_minus_motion_anchor_ms=c["sensorlogger_location_minus_motion_median_derived_utc_anchor_ms"],
           input=meta,mask_input_sha=f120.mask_sha(ids),counts=cnt,
           eligible_to_score=clock_pass and bool(ids),
           reference_coordinates_parsed=False,old_targets_read=False)
    dump(r,a.registration)
def score(a):
    assert sha(a.base)==BASE_LOCK and sha(a.registration)==a.registration_sha
    base=json.loads(a.base.read_text());lock=json.loads(a.registration.read_text())
    assert (lock["eligible_to_score"] and lock["reference_coordinates_parsed"] is False and
            lock["archive_sha256"]==sha(a.archive) and lock["new_code_sha256"]==sha(Path(__file__)) and
            base["code_sha"]==sha(Path(f120.__file__)))
    ids,cnt,meta,data=inspect(a.archive,True)
    assert f120.mask_sha(ids)==lock["mask_input_sha"] and cnt==lock["counts"] and meta==lock["input"]
    g,pe,q,r,rp,v,refstats=data
    def items(lag):
        out=[]
        for i,z in enumerate(ids):
            x=anchor_record(z,g,pe,q,r,rp,v,lag)
            if x is not None:
                s=x[0]+x[7]-.5*np.linalg.norm(pe[z[2]]-pe[z[1]])
                out.append((i,x,s))
        return out
    all_rows={lag:items(lag) for lag in SHIFTS}
    common=set.intersection(*({i for i,_,_ in z} for z in all_rows.values()))
    def ev(rows):
        X=np.asarray([x for _,x,_ in rows])
        E=np.stack((np.asarray([e for _,_,e in rows]),X[:,0]))
        return f120.predict(X,E,base["params"])
    out=dict(session=SESSION,participant=PERSON,registration_sha256=a.registration_sha,
             frozen_base_sha256=BASE_LOCK,counts=cnt,reference=refstats,center_order=["endpoint_linear","two_anchor_bridge"],
             n_primary=len(all_rows[0]),primary=ev(all_rows[0]),n_common_clock=len(common),
             sensitivity_common={str(k/NS):ev([r0 for r0 in z if r0[0] in common]) for k,z in all_rows.items()} if common else {})
    dump(out,a.output)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("freeze","score"));p.add_argument("archive",type=Path)
    p.add_argument("base",type=Path);p.add_argument("registration",type=Path)
    p.add_argument("--registration-sha");p.add_argument("--output",type=Path)
    a=p.parse_args()
    (freeze if a.phase=="freeze" else score)(a)
if __name__=="__main__":main()

