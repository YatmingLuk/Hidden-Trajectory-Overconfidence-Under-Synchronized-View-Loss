"""Fixed expected width, same center: practical mask-sign calibration pilot."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd import map_pilot as p

MAP_NAMES=("kuramae","hongo")
WORLD_NAMES=p.WORLDS
METHODS=("pooled","by_sign","matched_width")
SIGNS=np.array((0,-1,1))
GROUPS=[np.flatnonzero(np.sign(p.K)==s) for s in SIGNS]
WEIGHT=np.zeros(len(p.K))
for g in GROUPS:
    WEIGHT[g]=1/(3*len(g))


def radii(err, signs):
    if err.ndim!=1 or signs.shape!=err.shape or not np.isin(signs,SIGNS).all() or not np.isfinite(err).all() or np.any(err<0):
        raise ValueError("invalid calibration residuals")
    pool=p.half_width(err)
    counts=[int(np.sum(signs==s)) for s in SIGNS]
    by=np.array([p.half_width(err[signs==s]) for s in SIGNS])
    if by.mean()<=0:
        raise ValueError("cannot normalize zero widths")
    matched=by*(pool/by.mean())
    lookup=np.argmax(np.sign(p.K)[:,None]==SIGNS,axis=1)
    arm_radii=np.stack((np.full(len(p.K),pool),by[lookup],matched[lookup]))
    if abs((arm_radii@WEIGHT)[2]-pool)>1e-12:
        raise AssertionError("width budget not equal")
    return arm_radii,counts


def train_fit(train,cal,world):
    f1,f,r0=p.calibrate(train,cal,world)
    _,x,y,base=p.matrix(cal,world)
    err=np.abs(base+f(x)-y)
    sr=np.array([np.sign(k) for _,_,k in cal])
    rs,counts=radii(err,sr)
    if rs[0,0]!=r0[-1]:
        raise AssertionError("original pooled width changed")
    return f1,f,r0,rs,counts


def evaluate(tr,draw,world,model):
    f1,f,r0,rs,_=model
    a,b,y,c=p.views(tr,draw,world)
    pos,x=map(np.array,zip(*(p.features(a,b,int(k),c) for k in p.K)))
    if not np.all(pos==pos[0]):
        raise AssertionError("position-only mask control changed")
    # Each control computes a single center and broadcasts it over all offsets.
    for pred,r in ((c/2,r0[0]),(c/2+float(f1(pos[0])),r0[1])):
        stat=p.scores(np.full(len(p.K),pred),y,r)
        if not np.all(stat==stat[0]):
            raise AssertionError("control score changed")
    center=c/2+f(x)
    z=np.stack([p.scores(center,y,r) for r in rs])
    if not np.all(z[:,:,2]==z[0,:,2]):
        raise AssertionError("MAE changed under width-only intervention")
    if abs((z[:,:,1]@WEIGHT)[0]-(z[:,:,1]@WEIGHT)[2])>1e-12:
        raise AssertionError("test width budget changed")
    return z


def group_reduce(z):
    return np.stack([z[...,g,:].mean(axis=-2) for g in GROUPS],axis=-2)


def summary(rows, old):
    seedmeans=np.array([rs.mean(axis=0) for rs in rows])
    g=group_reduce(seedmeans)
    expected=np.array(old["seed_arm_means"])[:,2,:,:]
    prior_error=float(np.max(np.abs(g[:,0,:,:]-expected)))
    if prior_error>=1e-12:
        raise AssertionError(f"original pooled scores changed: {prior_error}")
    offset=seedmeans.mean(axis=0)
    summary={}
    for idx,name in enumerate(METHODS):
        z=offset[idx]; mm=WEIGHT@z; worst=float(z[:,0].min())
        summary[name]=dict(mean=mm.tolist(),by_sign=g[:,idx].mean(axis=0).tolist(),
            by_offset=z.tolist(),minimum_offset_coverage=worst,
            max_undercoverage_from_nominal=max(0.,1-p.ALPHA-worst),
            mean_abs_sign_calibration_gap=float(np.mean(np.abs(g[:,idx].mean(axis=0)[:,0]-(1-p.ALPHA)))))
    rng=np.random.default_rng(10002)
    order=[]
    for z in rows:
        # First collapse arm costs to the exact public mixture per parent.
        delta=np.einsum("k,nkq->nq",WEIGHT,z[:,2]-z[:,0])[:,[0,3]]
        order.append(delta[rng.integers(len(delta),size=(2000,len(delta)))].mean(axis=1))
    interval=np.percentile(np.mean(order,axis=0),[2.5,97.5],axis=0)
    return dict(n=[len(z) for z in rows],prior_score_max_abs_error=prior_error,
                methods=summary,delta_ci_95_on_coverage_and_score=interval.tolist())


def run(paths):
    maps={}
    metadata={}
    for name in MAP_NAMES:
        fixture, prev=paths[name]
        raw=fixture.read_bytes()
        obj=json.loads(raw)
        if obj["license"]!="ODbL-1.0" or obj["attribution"]!="© OpenStreetMap contributors":
            raise ValueError("geometry attribution mismatch")
        ll=np.array([[n["lat_deg"],n["lon_deg"]] for n in obj["path_nodes"]])
        path=p.xy(ll,ll[0])
        maps[name]={"map":path,"straight":np.array([[0.,0.],[p.arc(path)[-1],0.]])}
        metadata[name]=dict(geometry_hash=hashlib.sha256(raw).hexdigest(),
                            prior_result=json.loads(prev.read_bytes()))
    buckets={}
    cal=[]
    for seed in p.SEEDS:
        tr,ca,fo,re=np.random.SeedSequence(seed).spawn(4)
        train,drop_tr=p.independent_synthetic(np.random.default_rng(tr),p.TRAIN)
        calibration,drop_cal=p.independent_synthetic(np.random.default_rng(ca),p.CAL)
        models={w:train_fit(train,calibration,w) for w in WORLD_NAMES}
        cal.append(dict(seed=seed,drop_train=drop_tr,drop_cal=drop_cal,
                        worlds={w:dict(assigned_n=m[4],radii_m=m[3].tolist()) for w,m in models.items()}))
        for dire,stream in (("forward",fo),("reverse",re)):
            rng=np.random.default_rng(stream)
            profiles={(n,g):x if dire=="forward" else x[::-1] for n in MAP_NAMES for g,x in maps[n].items()}
            arcs={k:p.arc(x) for k,x in profiles.items()}
            collect={(n,g,w):[] for n,g in profiles for w in WORLD_NAMES}
            for _ in range(p.TEST):
                draw=p.latent(rng)
                trj={k:p.trajectory(x,arcs[k],draw) for k,x in profiles.items()}
                for name, paths_for_site in maps.items():
                    if any(trj[name,g] is None for g in paths_for_site):
                        continue
                    for g in paths_for_site:
                        for w in WORLD_NAMES:
                            collect[name,g,w].append(evaluate(trj[name,g],draw,w,models[w]))
            for (name,g,w),vals in collect.items():
                buckets.setdefault((name,dire,w,g),[]).append(np.stack(vals))
    groups={}
    for (name,d,w,g),rows in buckets.items():
        groups["/".join((name,d,w,g))]=summary(rows,metadata[name]["prior_result"]["groups"][f"{d}/{w}/{g}"])
    return dict(scope="Synthetic geometry stress only; no field calibration",
                methods=METHODS,metrics=["coverage","mean_width_m","abs_error_m","interval_score_m"],
                offsets=p.K.tolist(),weights=WEIGHT.tolist(),calibration=cal,groups=groups,
                geometry_sha256={n:v["geometry_hash"] for n,v in metadata.items()})


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in MAP_NAMES:
        ap.add_argument("--"+name,type=Path,required=True)
        ap.add_argument("--"+name+"-prior",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    x=run({n:(getattr(a,n),getattr(a,n+"_prior")) for n in MAP_NAMES})
    a.out.write_text(json.dumps(x,separators=(",",":"),allow_nan=False)+"\n")

if __name__=="__main__":
    main()
