"""Round 07 synthetic speed-proxy pilot with one held-out mapped geometry."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.design import Grid, block, budget, offsets, payload
from pmsd.tampere import NS, xy

SEEDS = (701, 702, 703)
TRAIN, CAL, TEST = 256, 192, 160
ALPHA, LAMBDA = .1, 16.
G = Grid(0, 24*NS, NS)
W = block(G, 10)
D = np.array(G.domain)
MASKS = {0: W} | {k:m for k,(m,_) in offsets(G,W,{j:[()] for j in D}).items()}
K = np.array(list(MASKS))
MODELS = ("endpoint", "position_only", "fusion")
WORLDS = ("informative", "null")
GEOMS = ("straight", "map")


def arc(path):
    s = np.r_[0., np.cumsum(np.linalg.norm(np.diff(path,axis=0),axis=1))]
    if np.any(np.diff(s)<=0):
        raise ValueError("zero-length route segment")
    return s


def procedural(rng):
    step=rng.uniform(8.,48.,size=12)
    step *= 300./step.sum()
    angle=np.cumsum(np.clip(rng.normal(0.,.85,size=12),-1.45,1.45))
    return np.vstack((np.zeros(2),np.cumsum(step[:,None]*np.column_stack((np.cos(angle),np.sin(angle))),axis=0)))


def walking_speed(rng):
    level=rng.uniform(.85,1.8)
    speed=np.empty(24)
    speed[0]=np.clip(level+rng.normal(0,.19),.15,2.4)
    for j in range(1,24):
        speed[j]=np.clip(level+.78*(speed[j-1]-level)+rng.normal(0,.16),.15,2.4)
    if rng.random()<.45:
        j=int(rng.integers(4,18)); span=int(rng.integers(2,6))
        speed[j:j+span]*=rng.uniform(.0,.18)
    return speed


def latent(rng):
    speed=walking_speed(rng)
    null=walking_speed(rng)
    return rng.random(),speed,null,rng.normal(0,1.5,(len(D),2)),rng.normal(0,.22,len(D))


def trajectory(path, s, draw):
    u,speed,_,_,_=draw
    progress=(s[-1]-65)*u+np.r_[0.,np.cumsum(speed)]
    if progress[-1]>=s[-1]:
        raise AssertionError("synthetic walk hit route end")
    p=np.column_stack([np.interp(progress,s,path[:,i]) for i in range(2)])
    chord=float(np.linalg.norm(p[-1]-p[0]))
    if chord<2:
        return None
    return p,chord,(p[-1]-p[0])/chord


def views(tr, draw, world):
    p,chord,v=tr
    _,speed,null,noise_a,noise_b=draw
    a_res=(p[D]+noise_a-p[0])@v-chord*D/24
    b=(speed if world=="informative" else null)[D]+noise_b-chord/24
    a={int(j):[(x,)] for j,x in zip(D,a_res)}
    b={int(j):[(x,)] for j,x in zip(D,b)}
    return a,b,float((p[G.q]-p[0])@v),chord


def features(a,b,k,chord):
    ma=W;mb=MASKS[k]
    if G.q not in ma or G.q not in mb or budget(a,ma)!=(10,10) or budget(b,mb)!=(10,10):
        raise AssertionError("paired mask semantics broken")
    arr=np.asarray(payload(G,a,b,ma,mb,dim_a=1,dim_b=1))
    pos=np.r_[chord, arr[:,[0,2]].ravel()]
    fus=np.r_[chord, arr[:,:4].ravel()]
    return pos,fus


def fit(x,y):
    mu=x.mean(axis=0)
    scale=np.maximum(x.std(axis=0),1e-8)
    z=(x-mu)/scale
    ymean=y.mean()
    beta=np.linalg.solve(z.T@z+LAMBDA*np.eye(x.shape[1]),z.T@(y-ymean))
    return lambda xx: (xx-mu)/scale@beta+ymean


def half_width(err):
    rank=int(np.ceil((len(err)+1)*(1-ALPHA)))
    if rank>len(err):
        raise ValueError("not enough independent calibration draws")
    return float(np.sort(err)[rank-1])


def choose(rng,i):
    group=(0,-1,1)[i%3]
    return 0 if group==0 else int(rng.choice(K[np.sign(K)==group]))


def independent_synthetic(rng,n):
    rows=[]
    dropped=0
    for i in range(n):
        p=procedural(rng)
        draw=latent(rng)
        k=choose(rng,i)
        tr=trajectory(p,arc(p),draw)
        if tr is None:
            dropped+=1
        else:
            rows.append((tr,draw,k))
    return rows,dropped


def matrix(rows,world):
    xp=[];xf=[];target=[];base=[]
    for tr,draw,k in rows:
        a,b,y,c=views(tr,draw,world)
        pp,ff=features(a,b,k,c)
        xp.append(pp);xf.append(ff);target.append(y);base.append(c/2)
    return np.asarray(xp),np.asarray(xf),np.array(target),np.array(base)


def calibrate(train,cal,world):
    tp,tf,y,base=matrix(train,world)
    f1=fit(tp,y-base);f2=fit(tf,y-base)
    cp,cf,y,base=matrix(cal,world)
    widths=[half_width(np.abs(y-p)) for p in (base,base+f1(cp),base+f2(cf))]
    return f1,f2,widths


def scores(mid,y,r):
    err=np.abs(mid-y)
    return np.stack((err<=r,np.broadcast_to(2*r,err.shape),err,2*r+2/ALPHA*np.maximum(err-r,0)),axis=-1)


def evaluate(tr,draw,world,model):
    f1,f2,r=model
    a,b,y,c=views(tr,draw,world)
    xp,xf=map(np.array,zip(*(features(a,b,int(k),c) for k in K)))
    if not np.all(xp==xp[0]):
        raise AssertionError("position-only features changed with B mask")
    p1=float(c/2+f1(xp[0]))
    out=[]
    for i,mid in enumerate((np.full(len(K),c/2),np.full(len(K),p1),c/2+f2(xf))):
        sc=scores(mid,y,r[i])
        if i<2 and not np.all(sc==sc[0]):
            raise AssertionError("negative control was not invariant")
        out.append(np.stack((sc[0],sc[K<0].mean(axis=0),sc[K>0].mean(axis=0))))
    return np.stack(out)


def short_summary(seeds):
    # seeds each shape: parents x model x arm x metrics
    means=np.asarray([a.mean(axis=0) for a in seeds])
    deltas=[a[:,:,0:1,:]-a[:,:,1:,:] for a in seeds]
    bs=np.random.default_rng(7007)
    db=[]
    for d in deltas:
        index=bs.integers(0,len(d),size=(2000,len(d)))
        db.append(d[index].mean(axis=1))
    bs_mean=np.mean(db,axis=0)
    return dict(n=[len(a) for a in seeds], seed_arm_means=means.tolist(),
                arm_means=means.mean(axis=0).tolist(),
                seed_deltas=[d.mean(axis=0).tolist() for d in deltas],
                delta_ci_95=np.percentile(bs_mean,[2.5,97.5],axis=0).tolist())


def geometry_interaction(mapped,straight):
    # Paired subtraction within identical parent/speed/noise seeds.
    d=[(m[:,:,0:1,:]-m[:,:,1:,:])-(s[:,:,0:1,:]-s[:,:,1:,:]) for m,s in zip(mapped,straight)]
    rng=np.random.default_rng(7017)
    bs=[z[rng.integers(0,len(z),size=(2000,len(z)))].mean(axis=1) for z in d]
    return dict(seed_means=[z.mean(axis=0).tolist() for z in d],
                mean=np.mean([z.mean(axis=0) for z in d],axis=0).tolist(),
                ci_95=np.percentile(np.mean(bs,axis=0),[2.5,97.5],axis=0).tolist())


def run(map_path):
    raw=map_path.read_bytes()
    data=json.loads(raw)
    if data["attribution"] != "© OpenStreetMap contributors":
        raise ValueError("map provenance missing")
    ll=np.array([[n["lat_deg"],n["lon_deg"]] for n in data["path_nodes"]])
    mapped=xy(ll,ll[0])
    synthetic=np.array([[0.,0.],[arc(mapped)[-1],0.]])
    geometry={"map":mapped,"straight":synthetic}
    buckets={k:[] for k in ((d,w,g) for d in ("forward","reverse") for w in WORLDS for g in GEOMS)}
    fits=[]
    for seed in SEEDS:
        tr,ca,fo,re=map(np.random.default_rng,np.random.SeedSequence(seed).spawn(4))
        train,dt=independent_synthetic(tr,TRAIN)
        cal,dc=independent_synthetic(ca,CAL)
        models={w:calibrate(train,cal,w) for w in WORLDS}
        fits.append(dict(seed=seed,train_used=len(train),train_dropped=dt,cal_used=len(cal),
                         cal_dropped=dc,widths={w:[2*x for x in m[2]] for w,m in models.items()}))
        for direction,rng in (("forward",fo),("reverse",re)):
            accum={(w,g):[] for w in WORLDS for g in GEOMS}
            oriented={g:p if direction=="forward" else p[::-1] for g,p in geometry.items()}
            speeds={g:arc(p) for g,p in oriented.items()}
            for _ in range(TEST):
                draw=latent(rng)
                traj={g:trajectory(oriented[g],speeds[g],draw) for g in GEOMS}
                if any(v is None for v in traj.values()):
                    continue
                for (w,g), arr in accum.items():
                    arr.append(evaluate(traj[g],draw,w,models[w]))
            for (w,g),arr in accum.items():
                buckets[direction,w,g].append(np.stack(arr))
    return dict(scope="Map-constrained synthetic experiment; no measured passenger or phone signal",
                map_fixture_sha256=hashlib.sha256(raw).hexdigest(),
                map_credit=data["attribution"], map_license=data["license"],
                map_tangent_plane_arc_length_m=float(arc(mapped)[-1]), seeds=SEEDS,
                splits=dict(train_attempts=TRAIN,cal_attempts=CAL,test_attempts_per_direction=TEST),
                calibration=fits, models=MODELS, arms=["sync","left","right"],
                metrics=["coverage","width_m","abs_error_m","interval_score_m"],
                offsets=K.tolist(), exact_match_budget_per_view=[10,10],
                groups={"/".join(k):short_summary(a) for k,a in buckets.items()},
                map_minus_straight_sync_minus_shift={
                    f"{d}/{w}":geometry_interaction(buckets[d,w,"map"],buckets[d,w,"straight"])
                    for d in ("forward","reverse") for w in WORLDS})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--map",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.map),indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
