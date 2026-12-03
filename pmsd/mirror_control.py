"""Same physical path and sensor records, matched full-mask reflection."""
import argparse
from collections import namedtuple
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd import map_pilot as p
from pmsd.design import block, budget, offsets

T=24
D=np.arange(2,23)
MODES=("old_support","paired_support")
MODELS=("endpoint","fused","reflected_fused")
GROUPS=("sync","forward_left","forward_right")
View=namedtuple("View","a b chord target")


@dataclass(frozen=True)
class MirrorGrid:
    domain: tuple=tuple(range(2,23))
    q: int=12


G=MirrorGrid()
W=block(G,10)


def reflect(mask):
    return tuple(sorted(T-j for j in mask))


def build_masks():
    b={j:[()] for j in G.domain}
    fw={0:W} | {k:m for k,(m,_) in offsets(G,W,b).items()}
    rw={0:reflect(W)} | {k:m for k,(m,_) in offsets(G,reflect(W),b).items()}
    if set(rw)!=set(-k for k in fw) or tuple(reflect(G.domain))!=G.domain:
        raise AssertionError("reflection not a bijection")
    for k,m in fw.items():
        if reflect(m)!=rw[-k] or G.q not in m or G.q not in rw[-k] or budget(b,m)!=(10,10):
            raise AssertionError("full paired mask contract broken")
    return fw,rw


FW,RW=build_masks()
K=np.array(list(FW))
SIG_IDX=(K==0,K<0,K>0)
IDX={k:i for i,k in enumerate(K)}


def get_starts(u,d,L,mode):
    old_f=u*(L-65)
    old_r=65-d+u*(L-65)
    if mode==MODES[0]:
        return old_f,old_r
    if mode!=MODES[1]:
        raise ValueError("unknown support")
    lo,hi=max(0.,65-d),min(L-65,L-d)
    if lo>=hi:
        raise ValueError("no common physical support")
    a=lo+u*(hi-lo)
    return a,a


def track(path,s,start,speed):
    t=start+np.r_[0.,np.cumsum(speed)]
    if t[0]<-1e-12 or t[-1]>s[-1]+1e-12:
        raise ValueError("out of route")
    t=np.clip(t,0.,s[-1])
    return np.column_stack([np.interp(t,s,path[:,i]) for i in range(2)])


def view(track_,speed,noise_a,noise_b):
    chord=float(np.linalg.norm(track_[-1]-track_[0]))
    if chord<2:
        return None
    u=(track_[-1]-track_[0])/chord
    a=(track_[D]+noise_a-track_[0])@u-chord*D/T
    b=.5*(speed[D-1]+speed[D])+noise_b-chord/T
    truth=float((track_[G.q]-track_[0])@u-chord/2)
    return View(a,b,chord,truth)


def pair(path,s,draw,world,mode):
    u,speed,null,na,nb=draw
    x,y=get_starts(u,float(speed.sum()),float(s[-1]),mode)
    f=track(path,s,x,speed)
    r=(f if x==y else track(path,s,y,speed))[::-1]
    latent=speed if world=="informative" else null
    na=na[1:]; nb=nb[1:]
    vf=view(f,latent,na,nb)
    vr=view(r,latent[::-1],na[::-1],nb[::-1])
    if vf is None or vr is None:
        return None
    if mode==MODES[1]:
        if max(abs(vf.target+vr.target),abs(vf.chord-vr.chord),
               np.max(np.abs(vf.a+vr.a[::-1])),np.max(np.abs(vf.b-vr.b[::-1])))>1e-12:
            raise AssertionError("reflected paired evidence mismatch")
    return vf,vr


def feature(v,k,reverse=False):
    ma=RW[0] if reverse else FW[0]
    mb=RW[-k] if reverse else FW[k]
    a=~np.isin(D,ma); b=~np.isin(D,mb)
    if np.any(a[D==G.q]) or np.any(b[D==G.q]) or a.sum()!=len(D)-10 or b.sum()!=len(D)-10:
        raise AssertionError("paired budget or query visibility")
    return np.r_[v.chord,np.column_stack((np.where(a,v.a,0.),np.where(b,v.b,0.),a,b)).ravel()]


def procedural_draws(rng,n):
    rows=[]
    for i in range(n):
        path=p.procedural(rng)
        d=p.latent(rng)
        group=(0,-1,1)[i%3]
        k=0 if group==0 else int(rng.choice(K[np.sign(K)==group]))
        rows.append((path,p.arc(path),d,k,(i//3)%2))
    return rows


def train_fit(train,cal,world):
    def design(items):
        f,r,y,rev=[],[],[],[]
        for path,s,d,k,ori in items:
            pair_=pair(path,s,d,world,MODES[1])
            if pair_ is None:
                continue
            vf,vr=pair_
            f.append(feature(vf,k))
            r.append(feature(vr,k,True))
            y.append(vf.target if not ori else vr.target)
            rev.append(ori)
        return np.array(f),np.array(r),np.array(y),np.array(rev)
    f,r,y,rev=design(train)
    estimator=p.fit(np.where(rev[:,None],r,f),y)
    fc,rc,yc,d=design(cal)
    a,b=estimator(fc),estimator(rc)
    pr=np.where(d,b,a)
    sym=np.where(d,-1,1)*.5*(a-b)
    radii_=[p.half_width(np.abs(yc-z)) for z in (np.zeros(len(yc)),pr,sym)]
    return estimator,radii_,len(y),len(yc)


def evaluate(fr,rr,model,paired):
    est,radii_,_,_=model
    f=np.array([feature(fr,k) for k in K]); fm=np.array([feature(
        View(-fr.a[::-1],fr.b[::-1],fr.chord,-fr.target),k,True) for k in K])
    r=np.array([feature(rr,k,True) for k in K]); rm=np.array([feature(
        View(-rr.a[::-1],rr.b[::-1],rr.chord,-rr.target),k,False) for k in K])
    pf,pr=est(f),est(r)
    sf,sr=.5*(pf-est(fm)),.5*(pr-est(rm))
    if paired and np.max(np.abs(sf+sr))>1e-12:
        raise AssertionError("equivariant center control failed")
    out=[]
    for i,(a,b) in enumerate(((np.zeros(len(K)),np.zeros(len(K))),(pf,pr),(sf,sr))):
        s=np.stack((p.scores(a,fr.target,radii_[i]),p.scores(b,rr.target,radii_[i])))
        if i==0 and not np.all(s==s[:,:1,:]):
            raise AssertionError("endpoint mask invariance broken")
        out.append(np.stack([s[:,j,:].mean(axis=1) for j in SIG_IDX],axis=1))
    return np.stack(out)


def direction_interaction(arm):
    d=arm[...,0,:,:]-arm[...,1,:,:]
    return d[...,0:1,:]-d[...,1:,:]


def summarizer(seeds,paired=None):
    m=np.mean([z.mean(axis=0) for z in seeds],axis=0)
    delta=[direction_interaction(z) for z in seeds]
    rng=np.random.default_rng(11002)
    boots=[]
    for z in delta:
        boots.append(z[rng.integers(len(z),size=(2000,len(z)))].mean(axis=1))
    w=dict(n=[len(z) for z in seeds],mean=m.tolist(),
           direction_sync_shift_gap=np.mean([z.mean(axis=0) for z in delta],axis=0).tolist(),
           gap_ci_95=np.percentile(np.mean(boots,axis=0),[2.5,97.5],axis=0).tolist())
    if paired is not None:
        diff=[direction_interaction(b)-a for a,b in zip(delta,paired)]
        rng=np.random.default_rng(11003)
        bs=[z[rng.integers(len(z),size=(2000,len(z)))].mean(axis=1) for z in diff]
        w["paired_minus_old_gap"]=np.mean([z.mean(axis=0) for z in diff],axis=0).tolist()
        w["paired_minus_old_gap_ci_95"]=np.percentile(np.mean(bs,axis=0),[2.5,97.5],axis=0).tolist()
    return w


def geometry_only(path):
    s=p.arc(path)
    speed=np.full(T,1.3)
    diffs={}
    def residual(t):
        v=t[-1]-t[0]
        c=np.linalg.norm(v)
        return float((t[G.q]-t[0])@v/c-c/2)
    for mode in MODES:
        a=[]
        for u in np.linspace(0,1,2001):
            f,r=get_starts(u,float(speed.sum()),float(s[-1]),mode)
            a.append([residual(track(path,s,f,speed)),residual(track(path,s,r,speed)[::-1])])
        a=np.array(a)
        diffs[mode]=dict(p90_abs_m=np.percentile(np.abs(a),90,axis=0).tolist(),
                         max_residual_sum_m=float(np.max(np.abs(a.sum(axis=1)))))
    return diffs


def run(paths):
    maps={}
    hashes={}
    for name,path in paths.items():
        raw=path.read_bytes()
        obj=json.loads(raw)
        if obj["license"]!="ODbL-1.0" or obj["attribution"]!="© OpenStreetMap contributors":
            raise ValueError("unattributed map")
        ll=np.array([[z["lat_deg"],z["lon_deg"]] for z in obj["path_nodes"]])
        shape=p.xy(ll,ll[0])
        maps[name]={"map":shape,"straight":np.array([[0.,0.],[p.arc(shape)[-1],0.]])}
        hashes[name]=hashlib.sha256(raw).hexdigest()
    check={n:geometry_only(d["map"]) for n,d in maps.items()}
    scores={}; fits=[]
    for seed in p.SEEDS:
        tr,ca,te,_=map(np.random.default_rng,np.random.SeedSequence(seed).spawn(4))
        train=procedural_draws(tr,p.TRAIN)
        cal=procedural_draws(ca,p.CAL)
        models={w:train_fit(train,cal,w) for w in p.WORLDS}
        fits.append(dict(seed=seed,worlds={w:dict(radii_m=m[1],fit_n=m[2],cal_n=m[3]) for w,m in models.items()}))
        draws=[p.latent(te) for _ in range(p.TEST)]
        for site,shapes in maps.items():
            arcs={g:p.arc(x) for g,x in shapes.items()}
            accum={(mode,g,w):[] for mode in MODES for g in shapes for w in p.WORLDS}
            for d in draws:
                pairs={k:pair(shapes[k[1]],arcs[k[1]],d,k[2],k[0]) for k in accum}
                if any(x is None for x in pairs.values()):
                    continue
                for k,out in accum.items():
                    mode,_,world=k
                    a,b=pairs[k]
                    out.append(evaluate(a,b,models[world],mode==MODES[1]))
            for (mode,g,w),out in accum.items():
                scores.setdefault((site,g,w,mode),[]).append(np.stack(out))
    summary={}
    for (n,g,w,m),z in scores.items():
        summary["/".join((n,g,w,m))]=summarizer(z,scores[n,g,w,MODES[1]] if m==MODES[0] else None)
    return dict(scope="Synthetic reflected direction control; no field sampling",
                geometry_sha256=hashes,root_seeds=p.SEEDS,geom_only=check,fit_cal=fits,
                forward_masks=FW,reverse_masks_by_native_shift=RW,orientation=["forward","reverse"],
                models=MODELS,groups=GROUPS,metrics=["coverage","width_m","abs_error_m","interval_score_m"],
                scores=summary)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--kuramae",type=Path,required=True)
    a.add_argument("--hongo",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    z=a.parse_args()
    r=run({"kuramae":z.kuramae,"hongo":z.hongo})
    z.out.write_text(json.dumps(r,separators=(",",":"),allow_nan=False)+"\n")

if __name__=="__main__":
    main()
