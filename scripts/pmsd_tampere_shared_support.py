"""Shared-window support for a frozen-model device sensitivity replay; no scores."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pmsd.design import Grid, block, budget, offsets, payload
from pmsd.remote_zip import fetch_ranges
from pmsd.tampere import NS, brackets, phone, reference, xy
from scripts.tampere_cohort import S3, S4, logs, refs
from scripts.tampere_extract import SIZE, URL
from scripts.vienna_score import cells, nearest

def members(s):
    pix,one=(next(p for p in logs(s) if k in p) for k in ("GooglePixel7_","OnePlusNord2_"))
    return {"pixel":pix,"oneplus":one,"reference":refs(s)[0]}

def actual_phone(path,origin):
    g,coords,im,anchor_res,_,_=phone(path)
    values=[]; times=[]
    with path.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f):
            if len(row)==7 and row[0]=="ACC":
                v=list(map(float,row[3:6]))
                if np.isfinite(v).all():
                    times.append(int(row[2]))
                    values.append(v)
    k=np.argsort(times,kind="stable")
    tt=np.array(times,dtype=np.int64)[k]
    # Timestamp matching comes from the same archived parser, never outcome alignment.
    anchor=np.unique(im-tt)
    if len(anchor)!=1:
        raise ValueError("raw acceleration membership changed")
    return g,xy(coords,origin),im,np.array(values)[k],float(np.max(np.abs(anchor_res))/1e6)

def device_panel(d,grid,refxy):
    g,pe,a,acc,_=d
    s=grid.start_ns
    ij=[nearest(g,int(t)) for t in (s,grid.end_ns)]
    if None in ij:
        return None,"phone_boundary_unavailable"
    if any(grid.index(int(g[i])) in grid.domain for i in ij):
        raise ValueError("endpoint overlaps maskable cells")
    base=pe[ij[0]]; chord=pe[ij[1]]-base; dist=np.linalg.norm(chord)
    if dist<2:
        return None,"phone_chord_below_2m"
    u=chord/dist
    A=cells(g,(pe-base)@u-(g-s)/(24*NS)*dist,grid)
    B=cells(a,acc,grid)
    if not len(A[grid.q]) or not len(B[grid.q]):
        return None,"naturally_missing_target"
    w=block(grid,10)
    shifts={k:v[0] for k,v in offsets(grid,w,{j:[()]*len(b) for j,b in B.items()}).items()}
    return (A,B,shifts,w,u,float((refxy-base)@u-dist/2)),None

def embed(grid,A,B,w,v):
    a={j:[] if j in w else [(float(x),) for x in A[j]] for j in grid.domain}
    b={j:[] if j in v or not len(B[j]) else
        [(float(np.std(np.linalg.norm(B[j],axis=1))),)] for j in grid.domain}
    return np.asarray(payload(grid,a,b,w,v,1,1))

def reframe(A_source, chord_source, grid, refxy):
    """Project the unchanged A GPS observations with another observed phone chord."""
    s=grid.start_ns
    g,pe,*_=A_source
    cg,cp,*_=chord_source
    i,j=(nearest(cg,int(t)) for t in (s,grid.end_ns))
    if i is None or j is None:
        raise ValueError("missing observed chord")
    base=cp[i]
    chord=cp[j]-base
    dist=np.linalg.norm(chord)
    if dist<2:
        raise ValueError("short observed chord")
    u=chord/dist
    rewritten=cells(g,(pe-base)@u-(g-s)/(24*NS)*dist,grid)
    return rewritten,float((refxy-base)@u-dist/2)

def audit(root,s, collect_fixed=None, collect_frames=None, collect_geometry=None, collect_reveal_hook=None):
    m=members(s)
    r,rpos,qual=reference(root/m["reference"])
    origin=rpos[0]
    rp=xy(rpos,origin)
    d={k:actual_phone(root/f,origin) for k,f in m.items() if k!="reference"}
    lo=max([r[0]]+[t[0] for v in d.values() for t in (v[0],v[2])])
    hi=min([r[-1]]+[t[-1] for v in d.values() for t in (v[0],v[2])])
    windows=Counter();excluded=Counter();device={k:Counter() for k in d}
    angles=[]; target_diff=[]
    for st in range((int(r[0])//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        if st<lo:
            continue
        windows["shared_grid_attempts"]+=1
        tm=st+12*NS
        z=brackets(r,tm,1_250_000_000)
        if z is None:
            excluded["no_rover_midpoint_bracket"]+=1
            continue
        i,j=z
        rmid=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((tm-r[i])/(r[j]-r[i]))
        grid=Grid(st,st+24*NS,NS)
        q={}
        for k,v in d.items():
            ps,reason=device_panel(v,grid,rmid)
            if ps is None:
                device[k][reason]+=1
                continue
            q[k]=ps
            device[k]["with_matched_shift"]+=bool(ps[2])
            device[k]["with_mirrored_shift"]+=any(-n in ps[2] for n in ps[2])
        if len(q)!=2:
            excluded["one_or_both_device_windows_unavailable"]+=1
            continue
        ks=set(q["pixel"][2])&set(q["oneplus"][2])
        ks=sorted(k for k in ks if -k in ks)
        if not ks:
            excluded["no_common_mirrored_offsets"]+=1
            continue
        windows["common_mirrored_windows"]+=1
        windows["common_signed_offsets"]+=len(ks)
        if qual[i,0]==qual[j,0]==1:
            windows["both_rover_brackets_fix"]+=1
            windows["fix_common_signed_offsets"]+=len(ks)
            if collect_reveal_hook is not None:
                collect_reveal_hook(grid,q,d,r,rp,qual)
            if collect_geometry is not None:
                def mid(name):
                    gp,xy,*_=d[name]
                    i,j=[nearest(gp,int(t)) for t in (st,grid.end_ns)]
                    return (xy[i]+xy[j])/2
                p0,o0=mid("pixel"),mid("oneplus")
                up,yp=q["pixel"][-2:]
                uo,yo=q["oneplus"][-2:]
                axis=(up-uo)@(rmid-(p0+o0)/2)
                translation=((up+uo)/2)@(o0-p0)
                if not np.isclose(yp-yo,axis+translation,rtol=0,atol=1e-10):
                    raise ValueError("target decomposition does not add up")
                collect_geometry.append([float(yp-yo),float(axis),float(translation)])

        ua,ya=q["pixel"][-2:]; ub,yb=q["oneplus"][-2:]
        angles.append(float(np.rad2deg(np.arccos(np.clip(ua@ub,-1,1)))))
        target_diff.append(abs(ya-yb))
        for name,(A,B,sh,w,_,y) in q.items():
            S=embed(grid,A,B,w,w)
            for v in [w,*[sh[k] for k in ks]]:
                assert budget(B,w)==budget(B,v) and grid.q in v
                X=embed(grid,A,B,w,v)
                AA={j:a+1e5 if j in w else a for j,a in A.items()}
                BB={j:b*1e3+1e6 if j in v else b for j,b in B.items()}
                assert np.array_equal(X,embed(grid,AA,BB,w,v))
                assert np.array_equal(X[:,[0,2,4]],S[:,[0,2,4]]) and np.isfinite(X).all()
                windows["verified_payloads"]+=1
            if collect_fixed is not None and qual[i,0]==qual[j,0]==1:
                collect_fixed.setdefault(name,[]).append(({k:embed(grid,A,B,w,w if k==0 else sh[k])[:,:4]
                                                            for k in [0,*ks]},y))
            if collect_frames is not None and qual[i,0]==qual[j,0]==1:
                for frame in d:
                    AA,yy=reframe(d[name],d[frame],grid,rmid)
                    if name==frame and (any(not np.array_equal(A[j],AA[j]) for j in A) or yy!=y):
                        raise ValueError("native re-expression differs")
                    transformed={}
                    for k in [0,*ks]:
                        v=w if k==0 else sh[k]
                        clean=embed(grid,AA,B,w,v)
                        native=embed(grid,A,B,w,v)
                        if not np.array_equal(clean[:,1:],native[:,1:]):
                            raise ValueError("frame change affected B, flags or time")
                        changed={j:x+1e6 if j in w else x for j,x in AA.items()}
                        if not np.array_equal(clean,embed(grid,changed,B,w,v)):
                            raise ValueError("masked positions affect transformed prediction")
                        transformed[k]=clean[:,:4]
                    collect_frames.setdefault((name,frame),[]).append((transformed,yy))

    return dict(windows=dict(windows),excluded=dict(excluded),device=dict(device),
                gps_anchor_max_residual_ms={k:v[-1] for k,v in d.items()},
                own_phone_chord_angle_difference_deg_p50_p95=np.quantile(angles,[.5,.95]).tolist() if angles else None,
                own_phone_target_residual_abs_difference_m_p50_p95=np.quantile(target_diff,[.5,.95]).tolist() if target_diff else None)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    names=[n for s in (S3,S4) for n in members(s).values()]
    mf=a.raw/"f11_manifest.json"
    if a.download:
        z=fetch_ranges(URL,SIZE,names,a.raw,max_bytes=80*1024**2)
        mf.write_text(json.dumps(z,indent=2)+"\n")
    current=json.loads(mf.read_text())
    frozen=json.loads(Path("results/round05_tampere_cohort.json").read_text())["source"]["member_checks"]
    by=lambda rows:{x["path"]:x for x in rows if x["path"] in names}
    if by(current["member_checks"])!=by(frozen) or len(by(frozen))!=6:
        raise ValueError("selected raw members differ from R05")
    for m in current["member_checks"]:
        if hashlib.sha256((a.raw/m["path"]).read_bytes()).hexdigest()!=m["sha256"]:
            raise ValueError("modified archive member")
    results={"scope":"Same-carrier device/mount sensitivity preflight, not model scores",
             "manifest":current,"walks":{s:audit(a.raw,s) for s in (S3,S4)}}
    a.out.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    main()

