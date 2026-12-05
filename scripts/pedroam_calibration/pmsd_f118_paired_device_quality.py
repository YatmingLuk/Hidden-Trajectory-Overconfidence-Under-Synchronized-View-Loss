"""F118 native same-walk paired device audit; only Vienna source acquisitions."""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from pmsd.design import Grid, block
from pmsd.tampere import NS
from scripts.vienna_score import common_enu, members, nearest, setup, PHASE, LIMIT_CQ2D
from scripts.vienna_winter import read_ref
from scripts.pedroam_calibration.pmsd_f115_quality_join import ref_at
NAMES={
"13":"collected_data/16_12_2025/dataset_13/Pixel_9a/gnss_log_2025_12_16_14_21_56.txt",
"24":"collected_data/18_12_2025/dataset_24/Pixel_9a/gnss_log_2025_12_18_15_07_22.txt",
"33":"collected_data/15_01_2026/dataset_33/Pixel_9a/gnss_log_2026_01_15_14_18_33.txt",
}
SHIFTS=(-NS//4,0,NS//4)
COLS=("raw_accuracy","first30_ratio","previous30_visible_ratio")
def sha(f):
    with f.open("rb") as s:return hashlib.file_digest(s,"sha256").hexdigest()
def read_phone(f):
    p=[];h={}
    with f.open(encoding="utf-8-sig",newline="") as s:
        for x in csv.reader(s):
            if not x:continue
            if x[0].removeprefix("#").strip()=="Fix" and x[0].startswith("#"):
                h={k:i for i,k in enumerate(x)};continue
            if x[0]!="Fix":continue
            a=lambda key:x[h[key]]
            if a("Provider").casefold()!="gps" or a("MockLocation")!="0":continue
            ll=tuple(float(a(k)) for k in ("LatitudeDegrees","LongitudeDegrees","AltitudeMeters"))
            if not(-90<ll[0]<90 and -180<ll[1]<180):continue
            p.append((int(a("UnixTimeMillis"))*10**6,int(a("elapsedRealtimeNanos")),ll,float(a("AccuracyMeters") or "nan")))
    t,e=np.asarray([row[:2] for row in p],dtype=np.int64).T
    assert np.all(np.diff(t)>0) and np.all(np.diff(e)>0)
    v=np.asarray([z[2] for z in p]);q=np.asarray([z[3] for z in p])
    clock=t-e;mad=np.abs(clock-np.sort(clock)[len(clock)//2])/10**6
    return t,v,q,dict(utc_elapsed_abs_residual_ms_p95=float(np.percentile(mad,95)),native_fixes=len(t),
                           quality_known=int(np.sum(np.isfinite(q)&(q>0))))
def index_near(t,q):
    i=np.searchsorted(t,q)
    return min(range(max(0,i-1),min(len(t),i+1)),key=lambda k:(abs(int(t[k])-int(q)),k))
def pairs(t,u):
    for i,g in enumerate(t):
        j=index_near(u,g)
        delta=abs(int(u[j])-int(g))
        if delta<=NS//4 and index_near(t,u[j])==i:
            yield i,j,delta
def qstats(x):
    return np.quantile(x,[.05,.50,.95]).tolist() if len(x) else None
def rho(x,y):
    return float(np.corrcoef(rankdata(x),rankdata(y))[0,1]) if len(x)>2 and np.ptp(x)>0 and np.ptp(y)>0 else None
def good(x):return np.isfinite(x)&(x>0)
def retained_map(t,starts):
    a={}
    for s in sorted(starts):
        gr=Grid(int(s),int(s)+24*NS,NS); w=set(block(gr,10)); ds=set(gr.domain)
        for i in range(np.searchsorted(t,s+NS),np.searchsorted(t,s+23*NS)):
            k=gr.index(int(t[i]))
            if k in ds-w:a[i]=(int(s),-1 if k<gr.q else 1)
    return a
def previous(t,q,i,s):
    j=np.searchsorted(t,int(t[i])-30*NS)
    gr=Grid(s,s+24*NS,NS);w=set(block(gr,10))
    eligible=[q[k] for k in range(j,i) if good(q[k]) and gr.index(int(t[k])) not in w]
    return np.median(eligible) if len(eligible)>=10 else np.nan
def compact(rows):
    if not len(rows):return dict(n=0)
    q0,q1=rows[:,2],rows[:,3]
    e0,e1=rows[:,4:7],rows[:,7:10]
    ans=dict(n=len(rows),inter_phone_ms=qstats(rows[:,1]),
        reported_accuracy_q7_m=qstats(q0),reported_accuracy_q9_m=qstats(q1),
        q9_over_q7=qstats(q1/q0),nominal_error_q7_m=qstats(e0[:,1]),
        nominal_error_q9_m=qstats(e1[:,1]),nominal_error_q9_minus_q7_m=qstats(e1[:,1]-e0[:,1]),
        reported_accuracy_spearman=float(rho(q0,q1)),q_better_agrees_nominal_error={})
    for k,(a,b) in zip(COLS,[(q0,q1),(rows[:,10],rows[:,11]),(rows[:,12],rows[:,13])]):
        ix=good(a)&good(b);z=np.sign(a[ix]-b[ix])
        byshift={}
        if len(z):
            for l,d in enumerate(SHIFTS):
                y=(e0[ix,l]-e1[ix,l])
                byshift[str(d/NS)]=float(.5+.5*np.mean(z*np.sign(y)))
        ans["q_better_agrees_nominal_error"][k]=dict(n=int(ix.sum()),accuracy=byshift)
    ix=good(rows[:,12])&good(rows[:,13])
    if ix.any():
        s=np.sign(e0[ix]-e1[ix]);ans["rolling_common_support_accuracy"]={
          k:[float(.5+.5*np.mean(np.sign(a[ix]-b[ix])*s[:,h])) for h in range(3)]
          for k,(a,b) in zip(COLS,[(q0,q1),(rows[:,10],rows[:,11]),(rows[:,12],rows[:,13])])}
    return ans
def run(src,new):
    m0={z["path"]:z["sha256"] for z in json.loads((src/"r16_manifest.json").read_text())["member_checks"]}
    m1={z["path"]:z["sha256"] for z in json.loads((new/"manifest.json").read_text())["member_checks"]}
    out={}; retained_all={}
    for n,name in NAMES.items():
        _,ref,phone=members(n)
        for rel,root,check in [(ref,src,m0),(phone,src,m0),(name,new,m1)]:assert sha(root/rel)==check[rel]
        st,imu,rt,_,rxy,_,_,dual,_,frame=setup(src,n)
        assert frame["pass"]
        t,a,q,audit7=read_phone(src/phone);u,b,p,audit9=read_phone(new/name)
        assert np.array_equal(t,st)
        r,_,phase,cq=read_ref(src/ref);assert np.array_equal(r,rt)
        with (src/ref).open(encoding="utf-8-sig",newline="") as f:
            rr=list(csv.DictReader(f,delimiter="\t"))
        xyz=np.array([[float(x["WGS84 "+k].replace(",",".")) for k in "XYZ"] for x in rr])
        pa,ref_xy=common_enu(np.vstack([a,b]),xyz)
        assert np.array_equal(ref_xy,rxy)
        x,y=pa[:len(t)],pa[len(t):]
        valid=(phase==PHASE)&(cq<=LIMIT_CQ2D)
        cand=list(pairs(t,u));room=max(t[0],u[0],imu[0]);tq=(t>=room)&(t<room+30*NS)&good(q);up=(u>=room)&(u<room+30*NS)&good(p)
        assert tq.sum()>=10 and up.sum()>=10
        qbase,pbase=np.median(q[tq]),np.median(p[up])
        tkeep,ukeep=retained_map(t,dual),retained_map(u,dual)
        rows=[];retained=[];chord=[];roles=set()
        for i,j,d in cand:
            if not(good(q[i]) and good(p[j])):continue
            ea=[ref_at(rt,ref_xy,valid,int(t[i])+k) for k in SHIFTS]
            eb=[ref_at(rt,ref_xy,valid,int(u[j])+k) for k in SHIFTS]
            if any(z is None for z in ea+eb):continue
            k=tkeep.get(i)
            is_retained=k is not None and k==ukeep.get(j)
            lr=previous(t,q,i,k[0]) if is_retained else np.nan
            rr=previous(u,p,j,k[0]) if is_retained else np.nan
            row=[(int(t[i])-int(room))/NS,d/1e6,q[i],p[j],
                *np.linalg.norm(x[i]-np.array(ea),axis=1),*np.linalg.norm(y[j]-np.array(eb),axis=1),
                q[i]/qbase,p[j]/pbase,q[i]/lr,p[j]/rr]
            rows.append(row)
            if is_retained:
                retained.append(row);roles.add(k[0])
                ai,bi=(nearest(t,k[0]+d0*NS) for d0 in (0,24))
                if ai is not None and bi is not None:
                    direction=x[bi]-x[ai]
                    if np.linalg.norm(direction)>=2:
                        direction/=np.linalg.norm(direction)
                        pro=list(row)
                        pro[4:10]=[*np.abs((x[i]-np.array(ea))@direction),
                                   *np.abs((y[j]-np.array(eb))@direction)]
                        chord.append(pro)
        rows,retained=np.asarray(rows),np.asarray(retained)
        nspan=int(np.ceil(max(rows[:,0])/30))
        bins=[]
        for k in range(-1,nspan):
            sub=rows[(rows[:,0]>=30*k)&(rows[:,0]<30*(k+1))]
            if len(sub)<5:continue
            bins.append(dict(half_minute_bin=k,n=len(sub),q9_over_q7=float(np.median(sub[:,3]/sub[:,2])),
                q7=float(np.median(sub[:,2])),q9=float(np.median(sub[:,3])),
                error7=float(np.median(sub[:,5])),error9=float(np.median(sub[:,8]))))
        strict=retained[retained[:,1]<=50] if len(retained) else []
        retained_all[n]=retained
        out[n]=dict(hashes={"7pro":m0[phone],"9a":m1[name],"reference":m0[ref]}, member9a=name,
            audit_7pro=audit7,audit_9a=audit9,n_clock_pairs_raw=len(cand),retained_window_count=len(roles),
            prefix_accuracy_m={"7pro":float(qbase),"9a":float(pbase)}, all_both_reference=compact(rows),
            retained=compact(retained),retained_50ms=compact(strict),
            retained_shared_chord=compact(np.asarray(chord)),half_minute_bins=bins)
    # Device-offset-only correction gets its calibration from the other two dates.
    for n,z in retained_all.items():
        other=[r for m,r in retained_all.items() if m!=n and len(r)]
        if not len(z) or not other:continue
        c=float(np.exp(np.median([np.median(np.log(r[:,3]/r[:,2])) for r in other])))
        d=np.sign(z[:,2]-z[:,3]/c)
        truth=np.sign(z[:,5]-z[:,8])
        out[n]["other_date_device_scale"]={"training_dates":len(other),"q9_divisor":c,
            "accuracy_against_nominal_error":float(.5+.5*np.mean(d*truth)),
            "always_7pro_accuracy":float(.5-.5*np.mean(truth)),
            "always_9a_accuracy":float(.5+.5*np.mean(truth))}
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("vienna",type=Path);p.add_argument("companions",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(dict(scope="matched source rig fixes; no forest/old/new holdouts",by_rig=run(a.vienna,a.companions)),
                               sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()

