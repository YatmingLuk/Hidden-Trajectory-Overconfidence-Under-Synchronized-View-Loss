"""F120 prospective natural handheld replay; distinct AM2, not the reserved PM walk."""
import argparse,csv,hashlib,json,zipfile
from decimal import Decimal
from pathlib import Path
import numpy as np
from pmsd.tampere import NS,xy
from scripts.vienna_score import setup,members,features
from scripts.pmsd_pedroam_calibration_support import phone,ref,text
from scripts.pedroam_calibration.pmsd_f116_whole_walk import qrows,raw_q,anchor_record,subset,var
from scripts.pedroam_calibration.pmsd_f116_whole_walk import fit_all,Z,raw_features
from scripts.pedroam_calibration.pmsd_f120_center_width import panel,metrics,factor
from scripts.pedroam_calibration.pmsd_f120_am2_input_check import run as clock_only
ARCHIVE="e68e3b50c78186cffdde60cd706393600661a901d26d50fa4a614acc16b58d3e"
NAME="phones/P02/gnsslogger/gnss_log_2026_04_22_11_44_27.txt"
IMU="phones/P02/sensorlogger/AccelerometerUncalibrated.csv"
GT="reference/P02/trajectory-gt.csv"
FIT=("13","33")
CAL="24"
def sha(path):
    with path.open("rb") as s:return hashlib.file_digest(s,"sha256").hexdigest()
def dump(x,path):
    path.write_text(json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
def bind(source,n):
    g,imu,r,pe,re,_,_,dual,_,frame=setup(source,n)
    assert frame["pass"]
    path=source/members(n)[2];t,ll,_,_=features(path)
    assert np.array_equal(t,g)
    q=raw_q(path,g,ll);valid=np.ones(len(r),bool)
    ids,_=subset(g,pe,imu,r,valid,q,lambda _:0,allowed=dual)
    return panel(g,pe,q,r,re,valid,ids)[0]
def test_bits(path,with_positions):
    assert sha(path)==ARCHIVE
    with zipfile.ZipFile(path) as z:
        g,ll,a,_,_=phone(z,NAME,IMU)
        with text(z,NAME) as f:t,ll2,q=qrows(f)
        assert np.array_equal(t,g) and np.array_equal(ll2,ll)
        with text(z,GT) as f:
            pairs=[(int(Decimal(v["observation_utc_seconds"])*NS),v["gt_valid"].lower() in {"1","1.0","true"})
                   for v in csv.DictReader(f)]
        assert all(j[0]>i[0] for i,j in zip(pairs,pairs[1:]))
        r=np.array([i for i,b in pairs if b],dtype=np.int64)
        valid=np.ones(len(r),bool)
        pe=xy(ll,ll[0])
        ids,cnt=subset(g,pe,a,r,valid,q,lambda lo:(int(lo)//NS+31)*NS)
        if not with_positions:
            return ids,cnt,None
        rt,rll,stats=ref(z,GT);assert np.array_equal(r,rt)
        rp=xy(rll,ll[0])
    return ids,cnt,(g,pe,q,r,rp,valid,stats)
def mask_sha(ids):
    return hashlib.sha256(json.dumps(ids,separators=(",",":")).encode()).hexdigest()
def freeze(a):
    clock=clock_only(a.am2)
    f=clock["phone_clock"]["flp"]["unfiltered_cross_app_time_differences"]
    assert f["n"]>=100 and f["absolute_ms_p95_max"][1]<=5
    ids,cnt,_=test_bits(a.am2,False)
    assert ids
    man={z["path"]:z["sha256"] for z in json.loads((a.vienna/"r16_manifest.json").read_text())["member_checks"]}
    for rel,d in man.items():assert sha(a.vienna/rel)==d
    fit=[bind(a.vienna,n) for n in FIT];cal=bind(a.vienna,CAL)
    lock=dict(protocol="F120 crossed-center/scale descriptive extension; separate from V1 and IdeaSpark S9",
        test="PedROAM P02 0422-AM2-2026; independent session from reserved P02 April 22 PM",
        route_class="ordinary natural handheld outdoor walk, not street-transfer",
        separation="use only Vienna source/independent dates, no PedROAM fit/calibration and no paired P04 in any other role",
        fit_vienna_ids=FIT,calibration_vienna_id=CAL,calibration_choice="largest existing Vienna source window count, before any AM2 targets",
        fit_n=list(map(len,fit)),calibration_n=len(cal),test_candidate_counts=cnt,code_sha=sha(Path(__file__)),mask_sha=mask_sha(ids),
        source_hashes=man,test_input_screen_sha256=sha(a.input_screen),test_archive_sha256=ARCHIVE,
        test_reference_positions_parsed=False,params=fit_all(fit,[cal]))
    dump(lock,a.lock)
def predict(X,E,p):
    g=np.sqrt(var(X,p["geometry"]))*p["geometry_q"]
    q=np.sqrt(var(X,p["challenger"]))*p["challenger_q"]
    plain=Z*np.sqrt(var(X,[np.log(1.15),0.]))
    loc=g/p["geometry_q"]*np.array([p["local_q"][str(int(a))+str(int(b))] for a,b in
        zip(X[:,6]>=p["fit_gap_cut"],X[:,4:6].mean(1)>=p["fit_quality_cut"])])
    zz=np.c_[np.ones(len(X)),(raw_features(X)-p["smooth_center"])/p["smooth_scale"]]
    smooth=np.exp(zz@p["smooth_coef"])*p["smooth_q"]
    S={k:[metrics(e,width) for e in E] for k,width in
      (("geometry",g),("quality",q),("plain",plain),("local",loc),("smooth",smooth))}
    return dict(metrics=S,contrasts={k:factor(S["geometry"],S[k]) for k in ("quality","plain","local","smooth")})
def score(a):
    assert sha(a.lock)==a.lock_sha
    lock=json.loads(a.lock.read_text()); assert lock["code_sha"]==sha(Path(__file__))
    ids,cnt,z=test_bits(a.am2,True)
    assert mask_sha(ids)==lock["mask_sha"] and cnt==lock["test_candidate_counts"]
    g,pe,q,r,rp,valid,refstats=z
    def items(lag):
        rows=[]
        for i,k in enumerate(ids):
            x=anchor_record(k,g,pe,q,r,rp,valid,lag)
            if x is not None:
                endpoint=.5*np.linalg.norm(pe[k[2]]-pe[k[1]])
                rows.append((i,x,float(x[0]+x[7]-endpoint)))
        return rows
    branches={k:items(k) for k in (-NS//4,0,NS//4)}
    common=set.intersection(*({i for i,_,_ in rows} for rows in branches.values()))
    def summarize(rows):
        X=np.array([x for _,x,_ in rows]);e=np.stack((np.array([v for _,_,v in rows]),X[:,0]))
        return predict(X,e,lock["params"])
    main=summarize(branches[0]);n=len(ids)
    dump(dict(test=lock["test"],lock_sha256=a.lock_sha,counts=cnt,reference=refstats,n_windows=n,
        center_order=["endpoint_linear","two_anchor_bridge"],primary=main,n_common_clock=len(common),
        sensitivity_common={str(k/NS):summarize([z for z in b if z[0] in common]) for k,b in branches.items()} if common else {}),a.output)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("phase",choices=("freeze","score"))
    p.add_argument("vienna",type=Path);p.add_argument("am2",type=Path);p.add_argument("input_screen",type=Path)
    p.add_argument("lock",type=Path);p.add_argument("--lock-sha");p.add_argument("--output",type=Path);a=p.parse_args()
    (freeze if a.phase=="freeze" else score)(a)
if __name__=="__main__":main()

