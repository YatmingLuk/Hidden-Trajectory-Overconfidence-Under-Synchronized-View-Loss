"""F122: source-frozen constant width and paired width allocation on a new archive."""
import argparse,csv,hashlib,json,zipfile
from decimal import Decimal
from pathlib import Path

import numpy as np
from pmsd.tampere import NS,xy
from scripts.pmsd_pedroam_calibration_support import phone,ref,text
from scripts.pmsd_pedroam_clock_crosscheck import load as crosscheck
from scripts.pedroam_calibration import pmsd_f120_am2_prospective as f120
from scripts.pedroam_calibration.pmsd_f116_whole_walk import Z,anchor_record,phi,q90,qrows,subset,var
from scripts.pedroam_calibration.pmsd_f120_center_width import metrics

SESSION="0421-AM-2026"
PERSON="P02"
IMU="phones/P02/sensorlogger/AccelerometerUncalibrated.csv"
LOC="phones/P02/sensorlogger/Location.csv"
GT="reference/P02/trajectory-gt.csv"
BASE="ea3a90daac601e44a5eeaaf48572f78dd4454d7068e084b759990e5b26ae05d9"
FRESH_SHA="616dfa6e24f9146bb87b117da23ec95800abf6a80dc42f92ff88a1ca38fa5539"

def sha(path):
    with path.open("rb") as s:return hashlib.file_digest(s,"sha256").hexdigest()
def dump(o,path):
    path.write_text(json.dumps(o,separators=(",",":"),sort_keys=True,allow_nan=False)+"\n")

def candidate(path,reference_positions):
    assert sha(path)==FRESH_SHA
    with zipfile.ZipFile(path) as z:
        gn,=[n for n in z.namelist() if n.startswith("phones/P02/gnsslogger/") and n.endswith(".txt")]
        assert gn=="phones/P02/gnsslogger/gnss_log_2026_04_21_11_45_32.txt"
        g,ll,a,_,_=phone(z,gn,IMU)
        with text(z,gn) as f:t,ll2,q=qrows(f)
        assert np.array_equal(t,g) and np.array_equal(ll,ll2)
        with text(z,GT) as f:
            flag=[(int(Decimal(s["observation_utc_seconds"])*NS),s["gt_valid"].lower() in {"true","1","1.0"})
                  for s in csv.DictReader(f)]
        assert all(b[0]>a0[0] for a0,b in zip(flag,flag[1:]))
        rk=np.array([t0 for t0,b in flag if b],dtype=np.int64)
        valid=np.ones(len(rk),bool)
        pe=xy(ll,ll[0]);ids,counts=subset(g,pe,a,rk,valid,q,lambda lo:(int(lo)//NS+31)*NS)
        inp=dict(phone_gps=len(g),phone_imu=len(a),reference_valid=len(rk),reference_total=len(flag),
            members={n:hashlib.file_digest(z.open(n),"sha256").hexdigest() for n in (gn,LOC,IMU,GT)})
        if not reference_positions:return ids,counts,inp,g,q,None
        rt,rl,stats=ref(z,GT);assert np.array_equal(rt,rk)
        rr=xy(rl,ll[0])
    return ids,counts,inp,g,q,(g,pe,q,rk,rr,valid,stats)
def input_scales(ids,g,q,p):
    # Recompute only predictor uncertainty, using observable relative times and row quality.
    out=[]
    for s,i,j,a,_,_ in ids:
        t=(g[a]-s)/NS;K=phi(t[:,None],t[None,:]);cross=phi(t,12.)
        h=np.linalg.solve(K+1.15*np.eye(2),cross)
        va=float(phi(12.,12.)-2*h@cross+h@K@h)
        if not all(np.isfinite(q[a])&(q[a]>0)):raise ValueError("quality unknown, register before any fallback scoring")
        sc=lambda z:np.sqrt(va+sum(h*h*np.exp(z[0]+z[1]*np.log(q[a]))))
        out.append((p["challenger_q"]*sc(p["challenger"]),p["geometry_q"]*sc(p["geometry"]),Z*sc([np.log(1.15),0.])))
    return np.asarray(out)
def checksum(x):return hashlib.sha256(np.ascontiguousarray(x,dtype="<f8").tobytes()).hexdigest()
def freeze(a):
    assert sha(a.base)==BASE
    b=json.loads(a.base.read_text());p=b["params"]
    assert sha(Path(f120.__file__))==b["code_sha"]
    for rel,h in b["source_hashes"].items():
        assert sha(a.vienna/rel)==h
    C=f120.bind(a.vienna,b["calibration_vienna_id"])
    assert len(C)==b["calibration_n"]==14
    # Half-widths frozen from source only, after F121 and before new reference coordinates.
    residual_half=q90(np.abs(C[:,0]),np.ones(len(C)))
    budget_half=float(np.mean(p["challenger_q"]*np.sqrt(var(C,p["challenger"]))))
    ids,cnt,inp,g,q,_=candidate(a.archive,False)
    f=crosscheck(a.archive,PERSON,"flp",8)
    cf=f["unfiltered_cross_app_time_differences"]
    clockpass=bool(cf and cf["n"]>=100 and cf["absolute_ms_p95_max"][1]<=5)
    scales=input_scales(ids,g,q,p) if ids else np.empty((0,3),float)
    z=dict(session=SESSION,participant=PERSON,scope="new recording and date; same P02 as F120, same campaign; one descriptive walk",
        base_lock_sha=BASE,code_sha=sha(Path(__file__)),fit=b["fit_vienna_ids"],cal=b["calibration_vienna_id"],
        archive_sha=FRESH_SHA,input=inp,counts=cnt,clock_same_fix=cf,clock_location_motion_ms=f["sensorlogger_location_minus_motion_median_derived_utc_anchor_ms"],
        clock_pass=clockpass,can_score=clockpass and bool(ids),source_calibration_windows=len(C),
        constants_halfwidth_m={"source_90_abs_residual":residual_half,"source_mean_quality_width":budget_half},
        test_input_scales_sha=checksum(scales),input_adapt_ratio=float(budget_half/scales[:,0].mean()) if len(scales) else None,
        input_mask_sha=f120.mask_sha(ids),reference_coordinates_parsed=False,old_test_outcomes_read=False)
    dump(z,a.lock)

def score(a):
    assert sha(a.base)==BASE and sha(a.lock)==a.expected_lock_sha
    l=json.loads(a.lock.read_text());base=json.loads(a.base.read_text());p=base["params"]
    assert l["can_score"] and l["reference_coordinates_parsed"] is False and l["code_sha"]==sha(Path(__file__))
    assert sha(Path(f120.__file__))==base["code_sha"]
    ids,cnt,inp,g,q,data=candidate(a.archive,True)
    assert cnt==l["counts"] and inp==l["input"] and f120.mask_sha(ids)==l["input_mask_sha"]
    scales=input_scales(ids,g,q,p)
    assert checksum(scales)==l["test_input_scales_sha"]
    g,pe,q,rt,rp,valid,reference=data
    branches={d:[anchor_record(z,g,pe,q,rt,rp,valid,d) for z in ids] for d in (-NS//4,0,NS//4)}
    assert all(x is not None for x in branches[0])
    common=[i for i in range(len(ids)) if all(v[i] is not None for v in branches.values())]
    c=l["constants_halfwidth_m"]
    q_source=np.full(len(ids),c["source_mean_quality_width"])
    h=dict(plain=scales[:,2],geometry=scales[:,1],quality_raw=scales[:,0],
        source_90_constant=np.full(len(ids),c["source_90_abs_residual"]),
        source_budget_constant=q_source,quality_matched_budget=scales[:,0]*l["input_adapt_ratio"])
    assert np.isclose(h["quality_matched_budget"].sum(),q_source.sum(),rtol=0,atol=1e-10)
    def aggr(sel,d):
        X=np.asarray([branches[d][i] for i in sel])
        # Validate the frozen choices match the byte-pinned F120 inference arithmetic.
        np.testing.assert_allclose(h["quality_raw"][sel],
            p["challenger_q"]*np.sqrt(var(X,p["challenger"])),rtol=1e-14,atol=1e-14)
        e=X[:,0]
        result={k:metrics(e,v[sel]) for k,v in h.items()}
        return dict(n=len(e),scores=result,
            matched_minus_constant={k:result["quality_matched_budget"][k]-result["source_budget_constant"][k]
                                   for k in ("coverage","width","interval_score","outside_penalty")})
    primary=aggr(list(range(len(ids))),0)
    dump(dict(session=SESSION,participant=PERSON,new_archive_sha=FRESH_SHA,registration_sha=a.expected_lock_sha,
              basis="bridge center, constants from frozen Vienna 24 only, width mass matched without test labels",
              primary=primary,n_common=len(common),reference=reference,counts=cnt,
              common_clock={str(d/NS):aggr(common,d) for d in (-NS//4,0,NS//4)} if common else {}),a.output)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("phase",choices=("freeze","score"))
    p.add_argument("vienna",type=Path);p.add_argument("archive",type=Path);p.add_argument("base",type=Path);p.add_argument("lock",type=Path)
    p.add_argument("--expected-lock-sha");p.add_argument("--output",type=Path);a=p.parse_args()
    (freeze if a.phase=="freeze" else score)(a)
if __name__=="__main__":main()
