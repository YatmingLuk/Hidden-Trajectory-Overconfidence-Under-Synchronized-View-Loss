"""F135: archive adapter for unchanged F134 Pilot A predictor and mask builder."""
import csv,hashlib,json,sys,zipfile
from pathlib import Path
from decimal import Decimal
import numpy as np
from pmsd.tampere import NS,xy,brackets
from scripts.pmsd_pedroam_calibration_support import phone,ref,text,GPS_UNIX,LEAP
sys.path.insert(0,str((Path(__file__).resolve().parent/'repo/scripts/pedroam_calibration/f134_pilot_a').resolve()))
import pilot_a as A
P='P02'
GN='phones/P02/gnsslogger/gnss_log_2026_04_22_10_42_01.txt'
IM='phones/P02/sensorlogger/AccelerometerUncalibrated.csv'
GT='reference/P02/trajectory-gt.csv'
LOC='phones/P02/sensorlogger/Location.csv'
PLAN='92944c9dde9368d55bfc3b9c7e381af2a1078b6a0e833a8c5d9051d64a22f791'
FIT='582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a'

def archive_inputs(z):
    g,ll,a,acc,stats=phone(z,GN,IM)
    return g,xy(ll,ll[0]),a,acc,ll,stats
def meta(z):
    with text(z,GT) as f:
        a=[]
        for r in csv.DictReader(f):
            ns=int(Decimal(r['observation_utc_seconds'])*NS)
            gp=int((Decimal(r['gps_week'])*604800+Decimal(r['gps_seconds'])+GPS_UNIX-LEAP)*NS)
            a.append((ns,r['gt_valid'].lower() in ('true','1','1.0'),abs(ns-gp)))
    t=np.array([r[0] for r in a],np.int64); assert np.all(np.diff(t)>0)
    v=np.array([r[1] for r in a]); ms=np.array([r[2] for r in a])/1e6
    # Use valid reference timestamps only, matching the release's native replay.
    return t[v],np.ones(v.sum(),bool),dict(n_ref=len(t),n_valid=int(v.sum()),ref_utc_vs_gps_max_ms=float(np.max(ms)))
def freeze(archive,weights,clock,lock):
    assert A.digest(Path(__file__).with_name('protocol.txt'))==PLAN
    assert A.digest(weights)==FIT
    c=json.loads(Path(clock).read_text())['flp']['unfiltered_cross_app_time_differences']
    assert c is not None and c['n']>=100 and c['absolute_ms_p95_max'][1]<=5, c
    fit=json.loads(Path(weights).read_text())['fit']
    with zipfile.ZipFile(archive) as z:
        ap=archive_inputs(z)
        rt,valid,rt_meta=meta(z)
        assert rt_meta['ref_utc_vs_gps_max_ms']<=5
        A.arrays=lambda _:ap[:5]
        A.rtk_meta=lambda *_:(rt,valid,rt_meta)
        A.PHONE=GN; A.REF=GT
        rows,cnts,mi=A.held_rows('.',fit)
        hashes={k:hashlib.file_digest(z.open(k),'sha256').hexdigest() for k in (GN,IM,GT,LOC)}
    x=dict(f134_fit_hash=FIT,protocol_hash=PLAN,code_sha=A.digest(__file__),f134_builder_sha=A.digest(A.__file__),
      archive_sha=A.digest(archive),member_hashes=hashes,phone_clock=c,support=cnts,metadata=mi,
      sensor_frame_health=ap[-1],forecasts=rows,coordinates_opened=False)
    A.dump(x,lock);print('freeze',A.digest(lock),c,cnts,mi,flush=True)
def score(archive,lock,h,output):
    assert A.digest(lock)==h
    a=json.loads(Path(lock).read_bytes()); assert A.digest(__file__)==a['code_sha'] and A.digest(A.__file__)==a['f134_builder_sha']
    assert A.digest(archive)==a['archive_sha'] and a['f134_fit_hash']==FIT
    with zipfile.ZipFile(archive) as z:
        g,pg,_,_,ll,_=archive_inputs(z); rt,rll,rf=ref(z,GT)
        rt0,_,_=meta(z);assert np.array_equal(rt,rt0)
        rp=xy(rll,ll[0])
    ds=[float(np.linalg.norm(pg[i]-rp[j])) for j,t in enumerate(rt) if (i:=A.nearest(g,int(t))) is not None]
    assert len(ds)>=10 and np.median(ds)<=20
    rows=a['forecasts']; tx={};nominal=0
    for shift in (-NS//4,0,NS//4):
        v=[]
        for r in rows:
            t=r['s']+12*NS+shift
            if not brackets(rt,t,A.GAP):continue
            ia,ib=r['endpoint_indices'];u=pg[ib]-pg[ia];L=np.linalg.norm(u)
            y=A.target(rt,rp,t,pg[ia],u/L)
            v.append(dict(r,y=int(y<=L/2)))
        tx[shift]=v
    common=set.intersection(*[{r['s'] for r in tx[h]} for h in tx])
    out=dict(session='0422-AM1-2026 P02',frozen_forecasts_sha256=h,f134_fit_hash=FIT,support=a['support'],
       phone_clock=a['phone_clock'],metadata=a['metadata'],frame_sanity=dict(pairs=len(ds),median_m=float(np.median(ds))),
       gt_metadata=rf,primary=A.score_rows(tx[0]),common_clock_window_count=len(common),
       clock_stress={str(k/NS):A.score_rows([r for r in v if r['s'] in common]) for k,v in tx.items()},
       scope='one ordinary handheld acquisition; same participant/campaign as prior other-session projects, distinct from all Pilot A fitting and scoring')
    A.dump(out,output);print({k:v for k,v in out['primary'].items() if k.endswith('all')},flush=True)
if __name__=='__main__':
    if sys.argv[1]=='freeze':freeze(*sys.argv[2:])
    elif sys.argv[1]=='score':score(*sys.argv[2:])
    else:raise ValueError(sys.argv[1])
