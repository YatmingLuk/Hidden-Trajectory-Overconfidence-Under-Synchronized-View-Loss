"""F116B: V1 reliability fit/freeze, then descriptive score on a new named rig."""
import argparse, csv, hashlib, json, zipfile
from collections import Counter
from datetime import datetime
from pathlib import Path
from statistics import NormalDist
import numpy as np
from scipy.optimize import minimize
from pmsd.design import Grid, block, offsets
from pmsd.tampere import NS, brackets, xy
from scripts.vienna_score import GAP, setup, members, nearest, features, common_enu
from scripts.vienna_pilot import qualify_clock
from scripts.pmsd_pedroam_calibration_support import phone, ref

P04_SHA="cc295689f6c26f2a33871835bfe0f6d14a578ad27feb9a76890569b3ad10dd48"
GN="phones/P04/gnsslogger/gnss_log_2026_04_23_13_38_32.txt"
MOTION="phones/P04/sensorlogger/AccelerometerUncalibrated.csv"
REF="reference/P04/trajectory-gt.csv"
PREF="dataset_forest_area/dataset_09/"
TEST_PHONE=PREF+"Google Pixel 9 Pro/gnss_log_2026_09_22_13_41_57.txt"
TEST_REF=PREF+"RTK_points.txt"
TEST_HASH=("34b9fe31a56e02cbe55f90f3c46e72eb7cbe1fa18afe691d4410bf660d9d5f08",
           "63d9821f8d77983a14704ef19c5b87b2c4708ae813fe06292a759e1927c0b9d9")
CODE=Path(__file__)
Z=NormalDist().inv_cdf(.95)
SHIFTS=(-NS//4,0,NS//4)
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def dump(x,path):path.write_text(json.dumps(x,sort_keys=True,separators=(",",":"))+"\n")
def qrows(f):
    vals=[]; h=None
    for row in csv.reader(f):
        if not row:continue
        if row[0].removeprefix("#").strip()=="Fix" and row[0].startswith("#"):
            h={s:i for i,s in enumerate(row)};continue
        if row[0]!="Fix":continue
        val=lambda k:row[h[k]]
        if val("Provider").casefold()!="gps" or val("MockLocation")!="0":continue
        x,y=map(float,[val("LatitudeDegrees"),val("LongitudeDegrees")])
        if not(-90<x<90 and -180<y<180):continue
        vals.append((int(val("UnixTimeMillis"))*10**6,int(val("elapsedRealtimeNanos")),
                     (x,y),float(val("AccuracyMeters") or "nan")))
    t,e=np.asarray([v[:2] for v in vals],dtype=np.int64).T
    assert np.all(np.diff(t)>0) and np.all(np.diff(e)>0)
    return t,np.asarray([v[2] for v in vals]),np.asarray([v[3] for v in vals])
def raw_q(file,t,lla):
    with file.open(encoding="utf-8-sig",newline="") as f: t2,ll,q=qrows(f)
    assert np.array_equal(t,t2) and np.array_equal(lla[:,:2],ll)
    return q

def subset(g,pg,imu,rt,valid,q,start,allowed=None):
    lo=max(g[0],imu[0],rt[0]); hi=min(g[-1],imu[-1],rt[-1])
    out=[];cnt=Counter()
    seq=range(int(start(lo)),int(hi)-24*NS+1,24*NS) if allowed is None else sorted(allowed)
    for s in seq:
        cnt["candidate"]+=1
        tm=s+12*NS
        b=brackets(rt,tm,GAP)
        if not b or not all(valid[x] for x in b):
            cnt["no_qualified_ref_time"]+=1;continue
        i,j=(nearest(g,t) for t in (s,s+24*NS))
        if i is None or j is None or np.linalg.norm(pg[j]-pg[i])<2:
            cnt["endpoints"]+=1;continue
        gr=Grid(s,s+24*NS,NS);W=block(gr,10)
        ca={k:np.searchsorted(g,[s+k*NS,s+(k+1)*NS]) for k in gr.domain}
        cb={k:[None]*int(np.diff(np.searchsorted(imu,[s+k*NS,s+(k+1)*NS]))[0]) for k in gr.domain}
        if np.diff(ca[gr.q])[0]==0 or not cb[gr.q]:
            cnt["no_native_center_support"]+=1;continue
        offs=offsets(gr,W,cb)
        if not any(-k in offs for k in offs):
            cnt["no_mirrored_pair"]+=1;continue
        ix=[k for cell,(aa,bb) in ca.items() if cell not in W for k in range(aa,bb)]
        L=[k for k in ix if g[k]<tm];R=[k for k in ix if g[k]>tm]
        if not L or not R:
            cnt["endpoint_only_fallback"]+=1;continue
        a=[L[-1],R[0]]
        qq=q[a]
        if not(np.isfinite(qq).all() and (qq>0).all()):cnt["quality_unknown"]+=1
        out.append((int(s),i,j,a,tuple(W),tuple(sorted(k for k in offs if -k in offs))))
        cnt["two_anchor"]+=1
    return out,dict(cnt)

def phi(x,y,T=24):
    return .42*(np.minimum(x,y)-x*y/T)
def anchor_record(ident,g,pg,q,rt,rp,valid,lag=0):
    s,i,j,a,_,_=ident;tm=s+12*NS;times=(g[a]-s)/NS
    K=phi(times[:,None],times[None,:]); cross=phi(times,12.)
    w=np.linalg.solve(K+1.15*np.eye(2),cross)
    L=float(np.linalg.norm(pg[j]-pg[i]));u=(pg[j]-pg[i])/L
    center=L/2.+float(w@((pg[a]-pg[i])@u-L*times/24.))
    base=float(phi(12.,12.)-2*w@cross+w@K@w)
    qq=q[a];logq=np.log(qq) if np.isfinite(qq).all() and (qq>0).all() else np.full(2,np.nan)
    query=tm+lag
    b=brackets(rt,query,GAP)
    if not b or not all(valid[x] for x in b):return None
    ii,jj=b
    point=rp[ii] if ii==jj else rp[ii]+(rp[jj]-rp[ii])*((query-int(rt[ii]))/int(rt[jj]-rt[ii]))
    y=float((point-pg[i])@u)
    return np.r_[y-center,base,w*w,logq,np.max(abs(times-12)),center]
def fit_rig(root,n):
    g,a,r,pe,re,_,_,dual,_,fr=setup(root,n)
    assert fr["pass"]; _,_,f=(root/k for k in members(n)); g2,lla,_,_=features(f);assert np.array_equal(g,g2)
    q=raw_q(f,g,lla)
    rows,counts=subset(g,pe,a,r,np.ones(len(r),bool),q,lambda x:x,allowed=dual)
    x=np.asarray([anchor_record(s,g,pe,q,r,re,np.ones(len(r),bool)) for s in rows])
    return x,counts
def cal_p04(path):
    assert sha(path)==P04_SHA
    from scripts.pmsd_pedroam_calibration_support import text
    with zipfile.ZipFile(path) as z:
        g,ll,a,_,_=phone(z,GN,MOTION)
        with text(z,GN) as f:t,ll2,q=qrows(f)
        assert np.array_equal(t,g) and np.array_equal(ll,ll2)
        assert np.isfinite(q).all() and (q>0).all()
        r,y,d=ref(z,REF)
    pp,rr=xy(ll,y[0]),xy(y,y[0])
    valid=np.ones(len(r),bool)
    sels,cnt=subset(g,pp,a,r,valid,q,lambda lo:(int(lo)//NS+31)*NS)
    x=np.asarray([anchor_record(s,g,pp,q,r,rr,valid) for s in sels])
    return x,cnt,d
def weights(panels):
    return np.concatenate([np.full(len(v),1/len(v)/len(panels)) for v in panels])
def q90(z,w):
    ii=np.argsort(z,kind="stable"); return float(z[ii[np.searchsorted(np.cumsum(w[ii]/sum(w)),.9)]])
def var(x,params):
    return x[:,1]+np.sum(x[:,2:4]*np.exp(params[0]+params[1]*x[:,4:6]),axis=1)
def raw_features(x):
    g=x[:,6];q=x[:,4:6].mean(1);d=abs(x[:,4]-x[:,5])
    return np.c_[g,q,d,g*q,g*d]
def fit_all(tr,ca):
    assert all(len(x)>0 and np.isfinite(x).all() for x in [*tr,*ca])
    x=np.concatenate(tr);u=np.concatenate(ca);w=weights(tr);v=weights(ca)
    def opt(upper):
        def fun(z):
            h=var(x,z)
            return .5*(w@(np.log(h)+x[:,0]**2/h))
        f=minimize(fun,[0.,0.],method="L-BFGS-B",bounds=[(-4,8),(0,upper)])
        assert f.success
        return f.x.tolist()
    geo,Q=opt(0),opt(3)
    gs,qs=np.sqrt(var(u,geo)),np.sqrt(var(u,Q));e=abs(u[:,0])
    gcut=float(np.median(x[:,6]));qcut=float(np.median(x[:,4:6].mean(1)))
    qg=q90(e/gs,v);qq=q90(e/qs,v)
    local={}
    for i in (False,True):
        for j in (False,True):
            k=((u[:,6]>=gcut)==i)&((u[:,4:6].mean(1)>=qcut)==j)
            local[str(int(i))+str(int(j))]=q90((e/gs)[k],v[k]) if k.any() else qg
    ff=raw_features(x);m=ff.mean(0);s=ff.std(0);s[s<1e-12]=1.
    def reg(v):return np.c_[np.ones(len(v)),(raw_features(v)-m)/s]
    T=reg(x)
    co=np.linalg.solve(T.T@(w[:,None]*T)+np.diag([0]+[.001]*5),T.T@(w*np.log(np.maximum(abs(x[:,0]),1e-6))))
    smq=q90(e/np.exp(reg(u)@co),v)
    return dict(geometry=geo,challenger=Q,geometry_q=qg,challenger_q=qq,fit_gap_cut=gcut,fit_quality_cut=qcut,
                local_q=local,smooth_center=m.tolist(),smooth_scale=s.tolist(),smooth_coef=co.tolist(),smooth_q=smq)

def open_test(root,only_times):
    a=root/TEST_PHONE;b=root/TEST_REF
    assert (sha(a),sha(b))==TEST_HASH
    g,ll,imu,_=features(a);q=raw_q(a,g,ll)
    with b.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    local=[datetime.strptime(v["Date/Time"].strip(),"%d.%m.%Y %H:%M:%S") for v in rows]
    opts,key=qualify_clock(g,local); assert key=="Vienna_civil_local_time"
    rt=opts[key][0]
    valid=np.array([x["Point Role"].strip()=="Fixed RTK" for x in rows])
    info=dict(unique_clock=key, overlapping_times={k:list(v[1:]) for k,v in opts.items()},
              native_fixes=len(g),native_imu_rows=len(imu),quality_known=int(np.sum(np.isfinite(q)&(q>0))),reference_rows=len(rt),reference_fixed_rows=int(valid.sum()))
    if only_times:
        # Use phone-derived ENU coordinates and reference timing/flags only.
        pg,_=common_enu(ll,np.empty((0,3)))
        out,cnt=subset(g,pg,imu,rt,valid,q,lambda lo:(int(lo)//NS+31)*NS)
        return out,cnt,info
    xyz=np.array([[float(v["WGS84 Cartesian "+k+" [m]"].replace(",",".")) for k in "XYZ"] for v in rows])
    pg,rp=common_enu(ll,xyz)
    near=[np.linalg.norm(pg[i]-rp[j]) for j,t in enumerate(rt) if valid[j] and (i:=nearest(g,int(t))) is not None]
    assert len(near)>=10 and np.median(near)<=20
    rows,cnt=subset(g,pg,imu,rt,valid,q,lambda lo:(int(lo)//NS+31)*NS)
    speed=np.linalg.norm(np.diff(rp,axis=0),axis=1)/np.diff(rt)*NS
    info.update(frame_comparison_n=len(near),frame_median_unadjusted_separation_m=float(np.median(near)),
                reference_speed_mps_quantiles=np.quantile(speed,[.1,.5,.9]).tolist())
    return rows,cnt,info,(g,pg,q,rt,rp,valid)

def report_metrics(x,p):
    finite=np.isfinite(x[:,4:6]).all(1);s=x[:,6]>=p["fit_gap_cut"]
    qbar=np.nan_to_num(x[:,4:6].mean(1),nan=0)
    h=qbar>=p["fit_quality_cut"]
    xx=x.copy();xx[~finite,4:6]=0
    geo=np.sqrt(var(xx,p["geometry"]));gs=geo*p["geometry_q"]
    nominal=Z*np.sqrt(var(xx,[float(np.log(1.15)),0.]))
    loc=geo*np.array([p["local_q"][str(int(i))+str(int(j))] for i,j in zip(s,h)])
    smooth=np.exp(np.c_[np.ones(len(x)),(raw_features(xx)-p["smooth_center"])/p["smooth_scale"]]@p["smooth_coef"])*p["smooth_q"]
    prop=np.sqrt(var(xx,p["challenger"]))*p["challenger_q"]
    methods={"plain":nominal,"geometry":gs,"local":np.where(finite,loc,gs),"smooth":np.where(finite,smooth,gs),"quality":np.where(finite,prop,gs)}
    groups={"all":np.ones(len(x),bool),"quality_observed":finite,"quality_unknown":~finite,
            "long_low_reported_error":finite&s&~h,"long_high_reported_error":finite&s&h}
    e=np.abs(x[:,0])
    out={}
    for label,m in groups.items():
        oo={}
        for k,z in methods.items():
            ls=2*z+20*np.maximum(e-z,0);cov=e<=z
            if m.any():
                oo[k]=dict(score=float(ls[m].mean()),coverage=float(cov[m].mean()),covered=int(cov[m].sum()),
                           width=float(2*z[m].mean()),center_mae=float(e[m].mean()))
        out[label]=dict(n=int(m.sum()),methods=oo)
    return out
def mask_digest(rows):
    return hashlib.sha256(json.dumps(rows,separators=(",",":")).encode()).hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("phase",choices=["freeze","score"])
    p.add_argument("source",type=Path);p.add_argument("calibration",type=Path);p.add_argument("test",type=Path)
    p.add_argument("lock",type=Path);p.add_argument("--lock-sha");p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.phase=="freeze":
        rows,cnt,info=open_test(a.test,True)
        tr=[fit_rig(a.source,n) for n in ("13","24","33")];ca,ca_counts,ca_info=cal_p04(a.calibration)
        ps=fit_all([z[0] for z in tr],[ca])
        m={v["path"]:v["sha256"] for v in json.loads((a.source/"r16_manifest.json").read_text())["member_checks"]}
        for rel,d in m.items():assert sha(a.source/rel)==d
        lock=dict(scope="new forest instrumented outdoor traversal, descriptive; source/test participant overlap unknown",
            protocol="RELIABILITY_WHOLE_WALK_PROTOCOL_V1.md at a8bb89c2f8f5091f892fa49176143367de7c01dc",
            source_walks={"13":"2025-12-16","24":"2025-12-18","33":"2026-01-15"},
            calibration_walk="PedROAM P04 0423-PM-2026, independent date; F36/F50 clock witness",
            test_walk="TU Wien November release, forest dataset_09, Pixel 9 Pro, 2026-09-22",
            protected_holdouts_opened=False,test_ref_coordinates_read=False,source_hashes=m,code_sha=sha(CODE),
            calibration_archive_sha=P04_SHA,test_member_hashes=dict(zip([TEST_PHONE,TEST_REF],TEST_HASH)),
            has_qualified_target=bool(rows),mask_input_set_sha=mask_digest(rows),fit_counts=[z[1] for z in tr],
            calibration_counts=ca_counts,calibration_reference_support=ca_info,test_counts=cnt,test_input_time_screen=info,
            params=ps)
        dump(lock,a.lock)
    else:
        assert a.lock_sha and sha(a.lock)==a.lock_sha
        lock=json.loads(a.lock.read_text()); assert sha(CODE)==lock["code_sha"] and lock["has_qualified_target"]
        rows,cnt,info,base=open_test(a.test,False)
        assert mask_digest(rows)==lock["mask_input_set_sha"] and cnt==lock["test_counts"]
        fits={k:[anchor_record(z,*base,k) for z in rows] for k in SHIFTS}
        nom=[r for r in fits[0] if r is not None]
        kk=[i for i in range(len(rows)) if all(fits[k][i] is not None for k in SHIFTS)]
        stress={str(k/NS):report_metrics(np.asarray([fits[k][i] for i in kk]),lock["params"]) for k in SHIFTS} if kk else {}
        dump(dict(lock_sha256=a.lock_sha,scope=lock["scope"],test_wall_support=cnt,clock_frame=info,
                primary=report_metrics(np.asarray(nom),lock["params"]),sensitivity_common_windows=len(kk),
                paired_ref_query_shift_seconds=stress),a.output)
if __name__=="__main__":main()

