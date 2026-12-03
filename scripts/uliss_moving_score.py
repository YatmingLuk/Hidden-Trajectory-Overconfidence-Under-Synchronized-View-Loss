"""Independent early moving-segment checks and unchanged R16 scoring."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.uliss import SEC, ref_value
from scripts.uliss_external_score import ARCHIVE, README, GAP, cohorts, prepare
from scripts.vienna_score import METRICS, describe, one_rig

CASES=(2,3,4,5)
SEGMENTS=((0,20),(20,40),(40,64))


def moving_align(g, pe, a, acc, r, foot, lo):
    arrays, norm, counts = [], [], []
    distances=lambda x: np.linalg.norm(x,axis=1)
    for beg,end in SEGMENTS:
        l,h=lo+beg*SEC,lo+end*SEC
        p,q=[],[]
        for t,x in zip(g,pe):
            if l<=t<h:
                y,_=ref_value(r,foot,t,GAP)
                if y is not None:
                    p.append(x)
                    q.append(y)
        arrays.append((np.array(p),np.array(q)))
        counts.append(len(p))
        v=acc[(a>=l)&(a<h)]
        norm.append(float(np.median(distances(v))) if len(v) else None)
    diag={"pairs_by_split":counts,"accel_norm_median_by_split":norm}
    if any(c<m for c,m in zip(counts,(10,12,12))):
        return None,{**diag,"gate":["insufficient_bracket_qualified_pairs"]}
    p,q=arrays[0]
    shift=np.median(p-q,axis=0)
    diag["holdouts"]=[]
    fail=[]
    if any(v is None or not 8<=v<=12 for v in norm):
        fail.append("acceleration_scale")
    for idx,(p,q) in enumerate(arrays[1:],start=1):
        residual=p-q-shift
        u,v=(x-np.median(x[:5],axis=0) for x in (p,q))
        up,vp=(float(np.percentile(distances(x),90)) for x in (u,v))
        vr=float(np.sqrt(np.mean(distances(v)**2)))
        rmse=float(np.sqrt(np.mean(distances(u-v)**2)))
        denom=np.linalg.norm(u)*np.linalg.norm(v)
        cosine=float(np.sum(u*v)/denom) if denom>0 else None
        med=float(np.median(distances(residual)))
        drift=float(np.linalg.norm(np.median(residual,axis=0)))
        diag["holdouts"].append(dict(handheld_p90_displacement_m=up,foot_p90_displacement_m=vp,
             foot_displacement_rms_m=vr,paired_displacement_cosine=cosine,paired_displacement_rmse_m=rmse,
             median_separation_m=med,norm_median_residual_vector_m=drift))
        if min(up,vp)<5: fail.append(f"holdout_{idx}_insufficient_movement")
        if cosine is None or cosine<.5 or rmse>max(5,.5*vr):
            fail.append(f"holdout_{idx}_relative_displacement")
        if med>10 or drift>5: fail.append(f"holdout_{idx}_translation_instability")
    diag["gate"]=fail or "pass"
    return (foot+shift if not fail else None),diag


def run(root):
    detail, rows, all_rig_summary={},{"S1":[],"S2":[]},[]
    ready={}
    for n in CASES:
        stage={}
        frame,data=prepare(root,n,align=moving_align,guard_early=True,audit=stage)
        group,key=cohorts(n)
        detail[key]=dict(source_group=group,frame=frame)
        if data is not None:
            ready[n]=data
            detail[key]["exclusions_and_initial_denominator"]=stage
    for n,data in ready.items():
        group,key=cohorts(n)
        z=one_rig(data,collect=rows[group])
        detail[key]["counts"]=z["counts"]
        detail[key]["aggregates"]=z["aggregates"]
        all_rig_summary.append(z["aggregates"])
    per={g:describe(rr) for g,rr in rows.items() if rr}
    equal={}
    if len(per)==2:
        for k in sorted(per["S1"].keys()&per["S2"].keys()):
            equal[k]=dict(people=2,mean=np.mean([v[k]["mean"] for v in per.values()],axis=0).tolist())
    alt=describe([{k:x["mean"] for k,x in z.items()} for z in all_rig_summary],unit="traversals")
    return dict(scope="Secondary moving-start replication; only ULISS 02–05; no static-start pooling",
        metric_order=METRICS, runs=detail,by_person=per,equal_person=equal,equal_traversal_sensitivity=alt)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","archive","readme","out"):
        p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args()
    for x,sha in ((a.archive,ARCHIVE),(a.readme,README)):
        if hashlib.sha256(x.read_bytes()).hexdigest()!=sha:
            raise ValueError("input differs from frozen SHA-256")
    out=run(a.root)
    out.update(source_doi="10.57745/ZCBIIB",version="2.1",license="Etalab Open Licence 2.0",
        archive_sha256=ARCHIVE,readme_sha256=README)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
