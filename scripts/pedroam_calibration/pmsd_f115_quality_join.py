"""F115: source-only Vienna per-fix quality audit. Outputs aggregates, not trajectories."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from pmsd.design import Grid, block, offsets
from pmsd.tampere import NS, brackets
from scripts.vienna_score import GAP, LIMIT_CQ2D, PHASE, features, members, nearest, setup
from scripts.vienna_winter import read_ref

SHIFT_NS=(-NS//4, 0, NS//4)
DATASETS=("13","24","33")

def quality_rows(path):
    rows=[]
    with path.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            if row[0].removeprefix("#").strip()=="Fix" and row[0].startswith("#"):
                ix={s:i for i,s in enumerate(row)}
                continue
            if row[0]!="Fix":
                continue
            get=lambda k:row[ix[k]]
            if get("Provider").casefold()!="gps" or get("MockLocation")!="0":
                continue
            x,y,z=map(float,[get("LatitudeDegrees"),get("LongitudeDegrees"),get("AltitudeMeters")])
            if not (-90<x<90 and -180<y<180):
                continue
            a=get("AccuracyMeters").strip()
            q=float(a) if a else np.nan
            rows.append((int(get("UnixTimeMillis"))*10**6,int(get("elapsedRealtimeNanos")),(x,y,z),q))
    return (np.array([v[0] for v in rows],np.int64),np.array([v[1] for v in rows],np.int64),
            np.array([v[2] for v in rows]),np.array([v[3] for v in rows]))

def ref_at(rt, rxy, valid, query):
    b=brackets(rt,query,GAP)
    if b is None or not all(valid[i] for i in b):
        return None
    i,j=b
    return rxy[i] if i==j else rxy[i]+(rxy[j]-rxy[i])*((query-int(rt[i]))/int(rt[j]-rt[i]))

def rho(x,y):
    if len(x)<4 or len(np.unique(x))<2 or len(np.unique(y))<2:
        return None
    return float(np.corrcoef(rankdata(x),rankdata(y))[0,1])

def summary(rows, quality):
    idx=np.array(sorted(rows),int)
    q=quality[idx]
    vals=np.array([rows[i] for i in idx])
    if not len(idx):
        return dict(n=0)
    nom=vals[:,1]
    fq,ct=np.unique(q,return_counts=True)
    exact=[dict(accuracy_m=float(k),n=int(n),median_separation_m=float(np.median(nom[q==k])))
           for k,n in zip(fq,ct)]
    return dict(n=len(q),n_levels=len(fq),accuracy_q05_q50_q95=np.quantile(q,[.05,.5,.95]).tolist(),
        error_q05_q50_q95=np.quantile(nom,[.05,.5,.95]).tolist(),
        spearman_by_reference_query_shift_seconds=dict(zip(map(str,(-.25,0.,.25)),[rho(q,vals[:,j]) for j in range(3)])),
        within_reported_radius_fraction=float(np.mean(nom<=q)),
        top_reported_values=sorted(exact,key=lambda x:(-x["n"],x["accuracy_m"]))[:8])

def audit(root,n):
    _,rfile,pfile=(root/k for k in members(n))
    manifest={v["path"]:v["sha256"] for v in json.loads((root/"r16_manifest.json").read_text())["member_checks"]}
    hashes={}
    for f in (rfile,pfile):
        h=hashlib.sha256(f.read_bytes()).hexdigest()
        key=f.relative_to(root).as_posix()
        assert h==manifest[key],key
        hashes[key]=h
    g,imu,rt,px,rx,_,_,dual,_,frame=setup(root,n)
    assert frame["pass"]
    g2,xyz,_,_=features(pfile)
    t,elapsed,ll,q=quality_rows(pfile)
    assert (np.array_equal(t,g) and np.array_equal(g2,g) and np.array_equal(ll,xyz)
        and np.all(np.diff(t)>0) and np.all(np.diff(elapsed)>0))
    r,c,rkind,cq=read_ref(rfile)
    assert np.array_equal(r,rt)
    valid=(rkind==PHASE)&(cq<=LIMIT_CQ2D)
    valid_quality=np.isfinite(q)&(q>0)
    rows={}
    nominal=0
    for i in np.flatnonzero(valid_quality):
        points=[ref_at(rt,rx,valid,int(g[i])+k) for k in SHIFT_NS]
        nominal+=int(points[1] is not None)
        if all(p is not None for p in points):
            rows[i]=np.linalg.norm(px[i]-np.array(points),axis=1)
    retained, projected, near, pair_windows=set(),{},set(),0
    rank_pairs=[]
    eligible_retained=set()
    exact_probe=dict(selected_anchor_occurrences=0, aligned_anchor_occurrences=0, both_anchors_aligned_windows=0)
    for s in sorted(dual):
        gr=Grid(s,s+24*NS,NS)
        a,b=(nearest(g,int(t)) for t in (s,s+24*NS))
        if a is None or b is None:
            continue
        axis=px[b]-px[a]; length=np.linalg.norm(axis)
        if length<2:
            continue
        w=block(gr,10)
        counts={j:[None]*int(np.searchsorted(imu,s+(j+1)*NS)-np.searchsorted(imu,s+j*NS)) for j in gr.domain}
        shifts=offsets(gr,w,counts)
        assert any(-k in shifts for k in shifts)
        idx=[i for i in range(np.searchsorted(g,s+NS),np.searchsorted(g,s+23*NS))
             if gr.index(int(g[i])) in gr.domain and gr.index(int(g[i])) not in w]
        eligible_retained.update(idx)
        left=[i for i in idx if int(g[i])<s+12*NS]
        right=[i for i in idx if int(g[i])>s+12*NS]
        if left and right:
            pair_windows+=1
            sel=[left[-1],right[0]]
            near.update(sel);exact_probe["selected_anchor_occurrences"]+=2
            exact_probe["aligned_anchor_occurrences"]+=sum(i in rows for i in sel)
            exact_probe["both_anchors_aligned_windows"]+=all(i in rows for i in sel)
        for i in idx:
            if i in rows:
                assert i not in projected # Vienna eligible windows are nonoverlapping
                retained.add(i)
                proj=[]
                for k in SHIFT_NS:
                    po=ref_at(rt,rx,valid,int(g[i])+k)
                    proj.append(abs(float((px[i]-po)@(axis/length))))
                projected[i]=proj
        for side in (left,right):
            used=[i for i in side if i in rows]
            for pi,i in enumerate(used):
                for j in used[pi+1:]:
                    if g[j]-g[i]<=2*NS and q[j]!=q[i]:
                        rank_pairs.append(np.sign(q[j]-q[i])*np.sign(np.array(projected[j])-projected[i]))
    return dict(hashes=hashes, native_position_rows=len(g), exact_unique_row_joins=len(t),
        finite_positive_accuracy=int(valid_quality.sum()), quality_levels_all=int(len(np.unique(q[valid_quality]))),
        nominal_reference_matches=nominal, robust_common_walk_fixes=summary(rows,q),
        dual_windows_with_anchor_pair=pair_windows,retained_source_fixes=len(eligible_retained),
        retained_matched_horizontal=summary({i:rows[i] for i in retained},q),
        retained_matched_projected=summary(projected,q),
        nearest_two_anchor_support=exact_probe, nearest_matched_horizontal=summary({i:rows[i] for i in near if i in rows},q),
        local_chord_rank=dict(n_pairs=len(rank_pairs), concordance_by_shift_seconds=dict(zip(map(str,(-.25,0.,.25)),
            ((np.mean(rank_pairs,axis=0)+1)/2).tolist()))) if rank_pairs else None,
        same_clock_sensitivity_query_shifts_seconds=[-.25,0,.25])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("vienna_source",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    d={n:audit(a.vienna_source,n) for n in DATASETS}
    a.out.write_text(json.dumps(dict(scope="Vienna existing source roles only; no protected labels or new holdout",
        timing="winter CET per existing source contract, same native GNSS fix, bracketing only",datasets=d),
        sort_keys=True,indent=2)+"\n")
if __name__=="__main__":
    main()

