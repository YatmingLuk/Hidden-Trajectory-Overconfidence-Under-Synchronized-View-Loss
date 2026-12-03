"""Fixed-axis, startup-aligned ULISS foot-target scoring, no predictor fitting."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.design import Grid, block, offsets
from pmsd.tampere import brackets
from pmsd.uliss import SEC, position_records, read_numeric, ref_value
from scripts.vienna_score import cells, common_enu, describe, ecef, nearest, one_rig

ARCHIVE = "4c8915b835707ba70c412241ecba212f80e595316d53f2593e94c823dedfcab1"
README = "01c599af45c1c318de52b3577d86892521617e71ddb65ff18616dd5a88e6e473"
GAP = SEC//2


def cohorts(n):
    return ("S1" if n <= 3 else "S2", f"TEST_{n:02d}")


def alignment(g, pe, a, acc, r, foot, lo):
    def pairs(start, end):
        p,q=[],[]
        for t,x in zip(g,pe):
            if not lo+start*SEC<=t<lo+end*SEC:
                continue
            y,_=ref_value(r,foot,t,GAP)
            if y is not None:
                p.append(x)
                q.append(y)
        return np.array(p),np.array(q)
    fit,st1=pairs(0,20)
    check,st2=pairs(20,40)
    move,st3=pairs(40,64)
    out=dict(fit_pairs=len(fit),static_holdout_pairs=len(check),walking_holdout_pairs=len(move))
    if len(fit)<10 or len(check)<10 or len(move)<12:
        return None, {**out,"gate":"too few pairs"}
    r2=lambda x:np.linalg.norm(x,axis=1)
    static=[float(np.percentile(r2(v-np.median(v,axis=0)),95)) for v in (st1,st2)]
    norms=[float(np.median(r2(acc[(a>=lo+start*SEC)&(a<lo+(start+20)*SEC)]))) for start in (0,20)]
    shift=np.median(fit-st1,axis=0)
    hold=float(np.median(r2(check-st2-shift)))
    mv=move-np.median(move[:5],axis=0)
    uv=st3-np.median(st3[:5],axis=0)
    motion=float(np.percentile(r2(uv),90))
    walk=float(np.median(r2(move-st3-shift)))
    err=float(np.sqrt(np.mean(r2(mv-uv)**2)))
    foot_rms=float(np.sqrt(np.mean(r2(uv)**2)))
    out.update(static_foot_p95_radius_m=static,static_median_acc_norm=norms,
               static_median_separation_m=hold,walk_foot_displacement_p90_m=motion,
               walk_median_separation_m=walk,walk_relative_displacement_mismatch_rms_m=err,
               walk_foot_displacement_rms_m=foot_rms)
    failures=[]
    if max(static)>2: failures.append("static_foot_not_stable")
    if not all(8<=v<=12 for v in norms): failures.append("acceleration_scale")
    if hold>5: failures.append("static_translation_holdout")
    if motion<5: failures.append("walking_holdout_insufficient_displacement")
    if walk>10 or err>max(5,.5*foot_rms): failures.append("walking_holdout_geometry")
    out["gate"]=failures or "pass"
    return (foot+shift if not failures else None),out


def prepare(root,n, align=alignment, guard_early=False, audit=None):
    group,name=cohorts(n)
    p=root/group/name
    f=read_numeric(p/"ground_truth/gt_trajectory.csv",3)
    r=np.rint(f[:,0]*SEC).astype(np.int64)
    if np.any(np.diff(r)<=0):
        raise ValueError("nonmonotonic reference")
    foot=f[:,[2,1]]
    imu=read_numeric(p/"raw_measurement/acceleration.csv",5)
    a=np.rint(imu[:,0]*SEC+imu[:,1]).astype(np.int64)
    ix=np.argsort(a,kind="stable")
    a,acc=a[ix],imu[ix,2:]
    pos,_,_=position_records(p/"raw_measurement/gnss.ubx")
    g=np.array(sorted(pos),dtype=np.int64)
    lla=np.array([[pos[t][0],pos[t][1],0.] for t in g])
    pe,_=common_enu(lla,ecef(lla))
    lo=max(g[0],a[0],r[0])
    hi=min(g[-1],a[-1],r[-1])
    re,frame=align(g,pe,a,acc,r,foot,lo)
    if re is None:
        return frame,None
    e,d,b=set(),set(),set()
    count=Counter()
    for s in list(range((int(lo)//SEC+41)*SEC,int(hi)-24*SEC+1,24*SEC))[1:]:
        count["later_windows_considered"]+=1
        if guard_early and s-3*SEC//2<lo+64*SEC:
            count["safety_margin_touch"]+=1
            continue
        tg=(s,s+12*SEC,s+24*SEC)
        def qual(t):
            return all(brackets(t,q,GAP) is not None for q in tg)
        if not qual(r):
            count["reference_unavailable"]+=1
            continue
        i,j=nearest(g,tg[0]),nearest(g,tg[-1])
        if i is None or j is None or np.linalg.norm(pe[j]-pe[i])<2:
            count["endpoint_unavailable_or_short"]+=1
            continue
        grid=Grid(s,s+24*SEC,SEC)
        A,B=cells(g,g,grid),cells(a,a,grid)
        W=block(grid,10)
        if not len(A[grid.q]) or not len(B[grid.q]):
            count["naturally_missing_midpoint"]+=1
            continue
        sh=offsets(grid,W,{j:[()]*len(v) for j,v in B.items()})
        if not sh:
            count["no_exact_shift"]+=1
            continue
        e.add(s)
        if min(sh)<0<max(sh): d.add(s)
        if qual(r-SEC) and qual(r+SEC): b.add(s)
    if audit is not None:
        audit.update(count)
    return frame,(g,a,r,pe,re,acc,e,d,b,frame)


def run(root):
    result, rows = {}, {"S1":[],"S2":[]}
    setup={n:prepare(root,n) for n in range(1,7)}
    for n,(frame,data) in setup.items():
        group,name=cohorts(n)
        result[name]={"source_group":group,"frame":frame}
        if data is not None:
            z=one_rig(data,collect=rows[group])
            result[name]["counts"]=z["counts"]
    by_person={k:describe(v) for k,v in rows.items() if v}
    # Do not silently construct a one-person "equal people" summary for
    # a comparator absent in the other person's data.
    equal={}
    if len(by_person)==2:
        for k in sorted(by_person["S1"].keys()&by_person["S2"].keys()):
            equal[k]=dict(people=2,mean=np.mean([v[k]["mean"] for v in by_person.values()],axis=0).tolist())
    return dict(frame_checks_and_support=result,by_person=by_person,equal_person_comparisons=equal)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("root","archive","readme","out"):
        p.add_argument("--"+n,required=True,type=Path)
    a=p.parse_args()
    for path,sha in ((a.archive,ARCHIVE),(a.readme,README)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
            raise ValueError("source file does not match frozen SHA-256")
    z=run(a.root)
    z.update(source_doi="10.57745/ZCBIIB",version="2.1",license="Etalab Open Licence 2.0",
             archive_sha256=ARCHIVE,readme_sha256=README)
    a.out.write_text(json.dumps(z,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
