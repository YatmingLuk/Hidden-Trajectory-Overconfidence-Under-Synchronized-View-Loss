"""Audit a compatible real-data input contract without fitting or scoring a model."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pmsd.design import Grid, block, budget, offsets, payload
from scripts.uliss_external_score import ARCHIVE, README, cohorts, prepare
from scripts.uliss_moving_score import CASES, moving_align
from scripts.vienna_score import EXPECTED, NS, cells, nearest, setup, members


def inventory_vienna(root, rig):
    _, _, phone = (root/k for k in members(rig))
    codes=Counter()
    orient=[]
    accel=[]
    with phone.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f):
            if not row or not row[0] or row[0].startswith("#"):
                continue
            codes[row[0]]+=1
            if row[0]=="OrientationDeg":
                v=[float(x) for x in row[3:6]]
                if len(v)==3 and np.isfinite(v).all():
                    orient.append(int(row[2]))
            elif row[0]=="UncalAccel":
                accel.append(int(row[2]))
    if not orient or not accel:
        raise ValueError("expected matched-clock input streams are absent")
    acc=np.array(accel,dtype=np.int64)
    oo=np.sort(np.array(orient,dtype=np.int64))
    i=np.searchsorted(oo,acc)
    dt=np.minimum(np.abs(oo[np.maximum(0,i-1)]-acc),
                  np.abs(oo[np.minimum(len(oo)-1,i)]-acc))
    return dict(row_counts=dict(sorted(codes.items())), finite_orientation_rows=len(oo),
                nearest_orientation_elapsed_time_ms_p50_p95_p99=
                    (np.quantile(dt,[.5,.95,.99])/1e6).tolist(),
                accel_exact_orientation_timestamp=int(np.count_nonzero(dt==0)),
                accel_within_50ms_of_orientation=int(np.count_nonzero(dt<=50_000_000)))


def inspect(data):
    # Independent position reference, not part of either feature path.
    g,a,_,pe,_,acc,eligible,dual,_,_=data
    obs={"A_chord_residual_m": [],"B_mean_accel_norm_mps2": [],"B_activity_sd_mps2": []}
    count=Counter()
    for s in sorted(eligible):
        g0,g1=(nearest(g,int(t)) for t in (s,s+24*NS))
        if g0 is None or g1 is None:
            continue
        grid=Grid(s,s+24*NS,NS)
        base=pe[g0]; chord=pe[g1]-base
        length=np.linalg.norm(chord)
        if length<2:
            continue
        axis=chord/length
        av=cells(g,(pe-base)@axis-(g-s)/(24*NS)*length,grid)
        bv=cells(a,acc,grid)
        W=block(grid,10)
        all_shifts=offsets(grid,W,{j:[()]*len(raw) for j,raw in bv.items()})
        shifts={k:v[0] for k,v in all_shifts.items() if -k in all_shifts}
        if not shifts:
            continue
        assert s in dual and grid.q in W
        count["windows"]+=1
        count["exact_offsets"]+=len(shifts)
        for j in grid.domain:
            if len(av[j]):
                obs["A_chord_residual_m"].append(float(np.mean(av[j])))
            if len(bv[j]):
                mag=np.linalg.norm(bv[j],axis=1)
                obs["B_mean_accel_norm_mps2"].append(float(np.mean(mag)))
                obs["B_activity_sd_mps2"].append(float(np.std(mag)))
        # A mean and B SD are distinct reductions. For B, reduce only
        # unmasked raw rows; a present zero must not be marked missing.
        def embed(A,B,V):
            rows={j:[] if j in W else [(float(x),) for x in A[j]] for j in grid.domain}
            aux={j:[] if j in V or not len(B[j]) else
                    [(float(np.std(np.linalg.norm(B[j],axis=1))),)] for j in grid.domain}
            return np.asarray(payload(grid,rows,aux,W,V,1,1))
        sync=embed(av,bv,W)
        for V in [W,*shifts.values()]:
            assert budget(bv,W)==budget(bv,V) and grid.q in V
            x=embed(av,bv,V)
            aa={j:(z+1e6 if j in W else z) for j,z in av.items()}
            bb={j:(z*1e5+1e6 if j in V else z) for j,z in bv.items()}
            assert np.array_equal(x,embed(aa,bb,V))
            assert np.array_equal(x[:,3], [bool(len(bv[j])) and j not in V for j in grid.domain])
            assert np.array_equal(x[:,[0,2,4]],sync[:,[0,2,4]])
            assert np.isfinite(x).all() and x.shape==(len(grid.domain),5)
            count["arm_payloads_verified"]+=1
            count["present_zero_activity_cells"]+=int(np.count_nonzero((x[:,1]==0)&(x[:,3]==1)))
            count["present_activity_cells"]+=int(np.sum(x[:,3]))
    return dict(counts=dict(count),features={k:dict(cells=len(v),
                     p05_median_p95=np.quantile(v,[.05,.5,.95]).tolist())
                     for k,v in obs.items()})


def run(a):
    j=json.loads(Path("results/pmsd_mirrored_real_scores.json").read_text())["symmetric_offsets_only"]["cohorts"]
    out={}
    for stage in ("vienna_r16","uliss_r17","uliss_r18"):
        ids=EXPECTED if stage=="vienna_r16" else ((6,) if stage=="uliss_r17" else CASES)
        z={}
        for n in ids:
            if stage=="vienna_r16":
                key=str(n)
                d=setup(a.vienna,n)
            else:
                _,key=cohorts(n)
                kw=dict(align=moving_align,guard_early=True) if stage=="uliss_r18" else {}
                _,d=prepare(a.uliss,n,**kw)
            row=inspect(d)
            prior=j[stage]["archived_support"][key]
            if (row["counts"]["windows"],row["counts"]["exact_offsets"])!=(prior["scored"],prior["offsets_passed_controls"]):
                raise ValueError(f"eligible matrix differs from frozen set: {key}")
            if stage=="vienna_r16":
                row["phone_orientation_inventory"]=inventory_vienna(a.vienna,n)
            else:
                row["raw_uliss_rotation_class"]="angular_rate (per source README)"
            z[key]=row
        out[stage]=z
    return dict(scope="Input semantics and matched payload support only; no training or model scores",
                features_quantiles="all physically populated cells in frozen selected windows before masking",
                cohorts=out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("uliss","archive","readme","vienna","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    for f,h in ((a.archive,ARCHIVE),(a.readme,README)):
        if hashlib.sha256(f.read_bytes()).hexdigest()!=h:
            raise ValueError("source SHA-256 mismatch")
    expected=json.loads(Path("results/round16_vienna_score.json").read_text())["extraction"]["member_checks"]
    if json.loads((a.vienna/"r16_manifest.json").read_text())["member_checks"]!=expected:
        raise ValueError("Vienna member manifest mismatch")
    a.out.write_text(json.dumps(run(a),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()

