"""Locked Round 07 scorer applied to nine pre-frozen Shanghai corridor proxies."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from pmsd import map_pilot as p

CANON="attachment_+0_lateral_+0"

def resample(samples, seed):
    rng=np.random.default_rng(seed)
    means=np.array([x.mean(axis=0) for x in samples])
    boot=[x[rng.integers(len(x),size=(2000,len(x)))].mean(axis=1) for x in samples]
    return dict(seed_mean=means.tolist(),mean=means.mean(axis=0).tolist(),
                ci_95=np.percentile(np.mean(boot,axis=0),[2.5,97.5],axis=0).tolist())

def run(fixture):
    raw=fixture.read_bytes()
    variants=json.loads(raw)["variants"]
    shapes={v:np.asarray(d["path_xy_m"]) for v,d in variants.items()}
    if len(shapes)!=9 or CANON not in shapes or not all(np.array_equal(v[[0,-1]],shapes[CANON][[0,-1]]) for v in shapes.values()):
        raise ValueError("unexpected geometry family")
    data={}; ns={"forward":[],"reverse":[]}; calibration=[]
    for seed in p.SEEDS:
        tr,ca,fo,re=map(np.random.default_rng,np.random.SeedSequence(seed).spawn(4))
        train,dt=p.independent_synthetic(tr,p.TRAIN)
        cal,dc=p.independent_synthetic(ca,p.CAL)
        models={w:p.calibrate(train,cal,w) for w in p.WORLDS}
        calibration.append(dict(seed=seed,train_dropped=dt,cal_dropped=dc,
                                widths={w:[2*x for x in m[2]] for w,m in models.items()}))
        for direction,rng in (("forward",fo),("reverse",re)):
            maps={v:x if direction=="forward" else x[::-1] for v,x in shapes.items()}
            paths={(v,"map"):x for v,x in maps.items()}
            paths.update({(v,"straight"):np.array([[0.,0.],[p.arc(x)[-1],0.]]) for v,x in maps.items()})
            lengths={k:p.arc(x) for k,x in paths.items()}
            rows={(w,v,g):[] for w in p.WORLDS for v,g in paths}
            accepted=0
            for _ in range(p.TEST):
                draw=p.latent(rng)
                ts={k:p.trajectory(x,lengths[k],draw) for k,x in paths.items()}
                if any(x is None for x in ts.values()):
                    continue
                accepted+=1
                for (w,v,g),out in rows.items():
                    # evaluate also asserts the two negative controls before returning.
                    out.append(p.evaluate(ts[v,g],draw,w,models[w])[2])
            ns[direction].append(accepted)
            for (w,v,g),out in rows.items():
                data.setdefault((direction,w,v,g),[]).append(np.stack(out))
    result={}
    for (d,w,v,g),a in data.items():
        mean=np.mean([x.mean(axis=0) for x in a],axis=0)
        if g=="straight":
            continue
        control=np.mean([x.mean(axis=0) for x in data[d,w,v,"straight"]],axis=0)
        contrast=lambda x: x[:,0:1,:]-x[:,1:,:]
        z=[contrast(x) for x in a]
        ref=[contrast(x) for x in data[d,w,CANON,"map"]]
        result["/".join((d,w,v))]=dict(map_mean=mean.tolist(),straight_mean=control.tolist(),
                      sync_minus_shift=resample(z,20261203),
                      change_vs_canonical=resample([x-y for x,y in zip(z,ref)],20261204))
    return dict(fixture_sha256=hashlib.sha256(raw).hexdigest(),n_common_per_seed=ns,
                calibration=calibration,models="Round 07 fused ridge with invariant endpoint/position controls",
                arms=["sync","left","right"],metrics=["coverage","width_m","abs_error_m","interval_score_m"],
                by_group=result)

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--geometry",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    x=a.parse_args()
    x.out.write_text(json.dumps(run(x.geometry),ensure_ascii=False,separators=(",",":"),allow_nan=False)+"\n")

if __name__=="__main__":
    main()
