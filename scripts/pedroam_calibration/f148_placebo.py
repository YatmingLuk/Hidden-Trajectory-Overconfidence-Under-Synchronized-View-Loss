"""F148: source-only equal-budget restoration of foreign IMU magnitudes."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from pmsd.design import Grid, block, offsets
from scripts.pedroam_calibration.f134_pilot_a.pilot_a import probabilities
from scripts.pedroam_calibration.pmsd_f116_source_probability import WALKS, sample
from scripts.vienna_score import NS, nearest, setup, target

LOCK = "582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a"
BRANCHES = [(s, arm) for s in (-1, 1) for arm in ("sync", "shift")]
METRICS = ("brier", "log_loss")
COMPARISONS = ("native_minus_placebo", "native_minus_coarse", "placebo_minus_coarse")

def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def stat(cells):
    nonempty = [x for x in cells if len(x)]
    return [float(np.log1p(sum(map(len, cells)))),
            float(np.mean([np.std(x) for x in nonempty])) if nonempty else 0.]

def blocks(bins, keys):
    keys = sorted(keys)
    return tuple((k - keys[0], bins[k]) for k in keys)

def candidates(root, rig):
    g, a, r, pe, re, acc, _, dual, _, frame = setup(root, rig)
    assert frame["pass"]
    x = []
    for s in sorted(dual):
        gr = Grid(s, s + 24*NS, NS)
        ia, ib = (nearest(g, int(t)) for t in (s, s+24*NS))
        if ia is None or ib is None:
            continue
        origin = pe[ia]
        v = pe[ib] - origin
        length = np.linalg.norm(v)
        if length < 2:
            continue
        axis = v / length
        A = {j: (pe[(g>=s+j*NS)&(g<s+(j+1)*NS)]-origin)@axis-j/24*length for j in gr.domain}
        B = {j: np.linalg.norm(acc[(a>=s+j*NS)&(a<s+(j+1)*NS)], axis=1) for j in gr.domain}
        w = set(block(gr, 10))
        ks = offsets(gr, tuple(sorted(w)), {j:B[j].tolist() for j in B})
        mag = min(k for k in ks if k > 0 and -k in ks)

        def ap(side):
            t = [A[j] for j in gr.domain if j not in w and side*(j-gr.q)>0 and len(A[j])]
            return float(np.median(np.concatenate(t))) if t else 0.

        arms = {}
        for k in (-mag, mag):
            sign = int(np.sign(k))
            v = set(ks[k][0])
            h = w | v
            assert gr.q in (w & v) and len(w) == len(v)
            common = [length/24, ap(-1), ap(1)]
            for side in (-1,1):
                common += stat([B[j] for j in gr.domain if j not in h and side*(j-gr.q)>0])
            for arm, keys in [("sync",v-w),("shift",w-v)]:
                assert gr.q not in keys
                arms[sign,arm] = (np.asarray(common), blocks(B, keys))
            # Form a cross-check that both rich arms implement equal removal budgets.
            assert sum(len(B[j]) for j in w-v)==sum(len(B[j]) for j in v-w)>0
            assert sum(bool(len(B[j])) for j in w-v)==sum(bool(len(B[j])) for j in v-w)>0
        y = float(target(r,re,s+12*NS,origin,axis) - length/2<=0)
        x.append(dict(y=y, speed=length/24, arms=arms, mag=mag))
    original = sample(root,rig)
    assert len(original) == len(x)
    for now, old in zip(x,original):
        np.testing.assert_equal([now["y"], now["speed"]], [old["y"], old["speed"]])
        for sign in (-1,1):
            c, native1 = now["arms"][sign,"sync"]
            c2, native2 = now["arms"][sign,"shift"]
            np.testing.assert_array_equal(c,c2)
            np.testing.assert_allclose([features(c,()),features(c,native1),features(c,native2)],
                                       old["pairs"][sign*now["mag"]], rtol=1e-14, atol=1e-14)
    return x

def features(c, occupied):
    seq = [x for _, x in occupied]
    return np.r_[c, stat(seq), int(bool(occupied))]

def replace(recipient, donor):
    if tuple(q for q,_ in recipient) != tuple(q for q,_ in donor):
        return None
    out = []
    for (q,x),(_,z) in zip(recipient,donor):
        n,m = len(x),len(z)
        # Preserve the relative positions of empty cells in the footprint too.
        if m<n or bool(n)!=bool(m):
            return None
        ii = ((2*np.arange(n)+1)*m)//(2*n) if n else np.empty(0,dtype=int)
        assert len(set(ii))==n
        out.append((q,z[ii]))
    assert [(q,len(x)) for q,x in out] == [(q,len(x)) for q,x in recipient]
    return tuple(out)

def score(p,y):
    p=np.asarray(p,float)
    z=np.clip(p,1e-12,1-1e-12)
    return np.stack(((p-y)**2, -y*np.log(z)-(1-y)*np.log1p(-z)),axis=-1)

def oracle():
    # True event probability is determined solely by native within-cell variance.
    same = ((0,np.array([0.,2.])),(1,np.array([0.,2.])))
    other = ((0,np.array([1.,1.])),(1,np.array([1.,1.])))
    def p(b):
        return .8 if stat([x for _,x in b])[1]>.5 else .2
    def expected(pred,truth):
        return score(pred,0)*(1-truth)+score(pred,1)*truth
    rows=[]
    for b in (same,other):
        null = [expected(p(replace(b,d)),p(b)) for d in (same,other)]
        rows.append(expected(p(b),p(b))-np.mean(null,axis=0))
    d=np.mean(rows,axis=0)
    assert np.all(d<0)
    np.testing.assert_allclose(d[0],-.18)
    short = ((0,np.array([0.])),(1,np.array([0.,2.])))
    assert replace(same,short) is None
    assert replace(same,((0,same[0][1]),(2,same[1][1]))) is None
    return dict(zip(METRICS,d.tolist()))

def rows_for(rigs,fit,rid):
    report=[]
    others = [d for d in WALKS if d!=rid]
    for t,rec in enumerate(rigs[rid]):
        for sign,arm in BRANCHES:
            c,native = rec["arms"][sign,arm]
            c_feat,n_feat=features(c,()),features(c,native)
            np.testing.assert_array_equal(features(c,replace(native,native)),n_feat)
            coarse,actual=probabilities(fit,[c_feat,n_feat],rec["speed"])["revisions"]
            null=[]
            counts={}
            move=[]
            for donor_rig in others:
                assert donor_rig!=rid
                ds=[]
                for d in rigs[donor_rig]:
                    placebo=replace(native,d["arms"][sign,arm][1])
                    if placebo is None:
                        continue
                    f=features(c,placebo)
                    np.testing.assert_array_equal(f[:-2],n_feat[:-2])
                    assert f[-1]==n_feat[-1]==1
                    ds.append(f)
                if ds:
                    q=probabilities(fit,ds,rec["speed"])["revisions"]
                    null.append(score(q,rec["y"]).mean(axis=0))
                    move.append(float(np.mean(abs(np.asarray(q)-coarse))))
                    counts[donor_rig]=len(ds)
            if not null:
                continue
            baseline,real,counterfactual=score(coarse,rec["y"]),score(actual,rec["y"]),np.mean(null,axis=0)
            report.append(dict(window=t,sign=sign,arm=arm,counts=counts,
                 diff=[real-counterfactual,real-baseline,counterfactual-baseline],
                 scores=[baseline,real,counterfactual],
                 absolute_probability_movement=[abs(actual-coarse),float(np.mean(move))]))
    return report

def summarize(rows):
    if not rows:
        return {"matched_windows":0}
    diffs = np.mean([r["diff"] for r in rows],axis=0)
    loss = np.mean([r["scores"] for r in rows],axis=0)
    np.testing.assert_allclose(diffs[0],diffs[1]-diffs[2],atol=1e-14)
    return dict(matched_windows=len(rows),
            one_donor_rig=sum(len(x["counts"])==1 for x in rows),
            two_donor_rigs=sum(len(x["counts"])==2 for x in rows),
            donor_windows_total=sum(sum(x["counts"].values()) for x in rows),
            diffs={k:dict(zip(METRICS,v.tolist())) for k,v in zip(COMPARISONS,diffs)},
            scores={k:dict(zip(METRICS,v.tolist())) for k,v in zip(("coarse","native","placebo"),loss)},
            mean_absolute_probability_movement=dict(zip(("native","placebo"),
                np.mean([z["absolute_probability_movement"] for z in rows],axis=0).tolist())))

def aggregate(rows_by_rig, common):
    result={}
    for sign,arm in BRANCHES:
        by_rig={}
        for rig, rows in rows_by_rig.items():
            group=[r for r in rows if (r["sign"],r["arm"])==(sign,arm) and
                   (not common or sum(x["window"]==r["window"] for x in rows)==len(BRANCHES))]
            by_rig[rig]=summarize(group)
        matched=[v for v in by_rig.values() if v["matched_windows"]]
        a=dict(rigs=len(matched),windows=sum(x["matched_windows"] for x in matched))
        if matched:
            a["diffs"]={k:{m:float(np.mean([x["diffs"][k][m] for x in matched]))
                              for m in METRICS} for k in COMPARISONS}
        result[f"{sign}/{arm}"]=dict(each_rig=by_rig,equal_rig=a)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    repo=Path(__file__).resolve().parents[2]
    lock=repo/"results/pedroam_calibration/F134_lock_summary.json"
    assert sha(lock)==LOCK
    pin=json.loads(lock.read_bytes())
    assert len(pin["source_files"])==9
    for fn, digest in pin["source_files"].items():
        assert sha(a.raw/fn)==digest, fn
    oracle_check=oracle()
    rigs={k:candidates(a.raw,k) for k in WALKS}
    assert {k:len(v) for k,v in rigs.items()} == pin["fit"]["fit_counts"]
    rr={k:rows_for(rigs,pin["fit"],k) for k in WALKS}
    out=dict(lock_sha256=LOCK,source_member_digests_verified=len(pin["source_files"]),
      protocol_commit="4e79d5bea6907ca20254f39116b583c4c93762da",
      scope="in-fit Vienna source diagnostic; no fitting, no holdout replay; foreign-device records not redistributed",
      numpy=np.__version__,scipy=scipy.__version__,original_windows={k:len(v) for k,v in rigs.items()},
      known_law_expected_native_minus_placebo=oracle_check,
      branch_specific=aggregate(rr,False),all_four_common_support=aggregate(rr,True))
    a.out.write_text(json.dumps(out,sort_keys=True,indent=2,allow_nan=False)+"\n")
    for typ in ("branch_specific","all_four_common_support"):
        print(typ)
        for k,v in out[typ].items():
            print(k,v["equal_rig"])

if __name__=="__main__":
    main()
