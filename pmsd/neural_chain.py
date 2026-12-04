"""Constructed end-to-end integration; no real pedestrians or field inference."""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import random

import numpy as np

from pmsd.day_inference import Trip, infer, summary_by_day
from pmsd.decision_kernel import Bounds, EndpointKNN, calibration, interpolation_residuals, s9
from pmsd.design import Grid, block, budget, offsets, check_split, paired_score, payload, sparse
from pmsd.reveal import ReferenceRecord, make_reveal

G=Grid(0,24_000_000_000,1_000_000_000)
W=block(G,10)
ALPHA=.1
THRESHOLD=dict(eps_c=.10,eps_e=.05,w_floor=.10,e_floor=.05)


@dataclass
class Panel:
    x: np.ndarray
    y: np.ndarray
    inventory: list
    reveals: np.ndarray
    reveal_baselines: np.ndarray
    reveal_truth: np.ndarray


def fixture(name,seed,n,informative,reveal=False):
    rng=np.random.default_rng(seed)
    rr=np.random.default_rng(seed+666)
    xx=[]; yy=[]; inventory=[]; vx=[]; bx=[]; vy=[]
    for i in range(n):
        amp=4*float(rng.choice([-1.,1.]))
        length=float(rng.uniform(19.,27.))
        t=(np.arange(25,dtype=float)-12)/4
        excursion=np.where(np.abs(t)<1,(1-t*t)**3,0)*amp
        acc=np.where(np.abs(t)<1,(-6+36*t*t-30*t**4)/16,0)*amp
        a={j:[(float(excursion[j]+rng.normal(0,.2)),)] for j in G.domain}
        b={j:[(float((acc[j] if informative else 0.)+rng.normal(0,.08)),)] for j in G.domain}
        if i%4 in (0,1):
            j=W[0] if i%4==0 else W[-1]
            b[j].append(b[j][0])
        legal=offsets(G,W,b)
        sides={1 if k>0 else -1 for k in legal}
        exp=({-1},{1},{-1,1},{-1,1})[i%4]
        if sides!=exp:
            raise AssertionError("constructed multiplicity support differs")
        count,sm=sparse(G,W,a,b,random.Random(seed*100000+i))
        masks=[
            (0,W,W),*((k,W,mb) for k,(mb,u) in sorted(legal.items()))]
        if count:
            masks.append(("sparse",*sm))
        index={}
        for k,ma,mb in masks:
            assert G.q in ma and G.q in mb
            assert budget(a,ma)==budget(a,W) and budget(b,mb)==budget(b,W)
            h=payload(G,a,b,ma,mb,1,1)
            # Exercise leak check for each available arm on first four support types.
            if i<4:
                a2={j:[(9e9,)]*len(a[j]) if j in ma else a[j] for j in G.domain}
                b2={j:[(-9e9,)]*len(b[j]) if j in mb else b[j] for j in G.domain}
                assert payload(G,a2,b2,ma,mb,1,1)==h
            index[k]=len(xx)
            xx.append(h); yy.append(amp)
        row=dict(key=f"{name}-{i:04}",person=f"{name}-person-{i:04}",day=f"{name}-day-{i//4:03}",
                 length=length,target=length/2+amp,indices=index)
        inventory.append(row)
        if reveal:
            refs=[ReferenceRecord(j*G.step_ns,j,(float(excursion[j]+rr.normal(0,.02)),),True) for j in W]
            baseline,revealed,flanks=make_reveal(G,a,b,W,12*G.step_ns,refs,1,1)
            assert flanks==(11,13) and baseline==xx[index[0]]
            bx.append(baseline); vx.append(revealed); vy.append(amp)
    return Panel(np.array(xx,np.float32),np.array(yy,np.float32),inventory,
                 np.array(vx,np.float32),np.array(bx,np.float32),np.array(vy,np.float32))


def n3cal(pred,p):
    data=[]
    for v in p.inventory:
        b=pred[v["indices"][0]]
        d={k:pred[i] for k,i in v["indices"].items() if isinstance(k,int) and k}
        data.append((v["target"],b,d))
    return dict(exact=calibration(data),legacy=calibration(data,legacy_equal_trip=True))


def positions(pred,p,padding=0):
    arr=np.array(pred,dtype=float,copy=True)
    for v in p.inventory:
        ix=list(v["indices"].values())
        arr[ix]+=np.array((-padding,0,padding))+v["length"]/2
    return arr


def by_side(pred,p,sign):
    out=[]
    for v in p.inventory:
        ix=v["indices"]
        d=tuple((k,tuple(pred[i])) for k,i in ix.items() if isinstance(k,int) and k*sign>0)
        if d:
            out.append(Trip(v["key"],v["person"],v["day"],v["target"],tuple(pred[ix[0]]),d))
    return out


def descriptions(pred,p,days):
    out={}
    for sign in (-1,1):
        r=by_side(pred,p,sign); s,n=summary_by_day(r,days,ALPHA)
        out[str(sign)]=dict(trips=int(n.sum()),delta_abs_error_m=float((s[:,2]-s[:,5]).sum()/n.sum()),
                           delta_coverage_pp=float(100*(s[:,0]-s[:,3]).sum()/n.sum()))
    return out


def sparse_description(pred,p):
    matched=[]
    for v in p.inventory:
        i=v["indices"]
        if "sparse" in i:
            matched.append([paired_score(pred[i[k]],v["target"],ALPHA)[:3] for k in (0,"sparse")])
    if not matched:
        return {"trips":0,"sync":None,"sparse":None}
    a,b=np.mean(matched,axis=0)
    return dict(trips=len(matched),sync=a.tolist(),sparse=b.tolist(),
                metric_order=["coverage","width_m","absolute_error_m"])


def endpoint_arm(p,train,cal,name):
    if name=="nearest_neighbor":
        model=EndpointKNN.fit([(v["key"],v["length"],24.,v["target"]) for v in train.inventory],15)
        def pred(l):
            return model.predict(l,24.)
    else:
        r=interpolation_residuals([(v["key"],v["length"],v["target"]) for v in cal.inventory])
        def pred(l):
            return tuple(l/2+x for x in r)
    output=np.empty((len(p.x),3))
    for v in p.inventory:
        a=pred(v["length"])
        for j in v["indices"].values():
            b=pred(v["length"])
            assert a==b
            output[j]=b
    return output


def fit(kind,seed,p):
    import torch
    from pmsd.synthetic import QuantileNet
    torch.manual_seed(seed)
    m=QuantileNet(kind)
    opt=torch.optim.AdamW(m.parameters(),lr=.002)
    tau=torch.tensor([.05,.5,.95])
    x,y=torch.from_numpy(p.x),torch.from_numpy(p.y)
    for _ in range(12):
        m.train()
        for ids in torch.randperm(len(x)).split(128):
            opt.zero_grad()
            err=y[ids,None]-m(x[ids])
            loss=torch.maximum(tau*err,(tau-1)*err).mean()
            loss.backward()
            opt.step()
    m.eval()
    return m


def archive_check(path):
    from pmsd.synthetic import summarize
    with gzip.open(path/"paired_scores.csv.gz","rt") as f:
        rows=list(csv.DictReader(f))
    for r in rows:
        for k in ("seed","trip","k"):
            r[k]=int(r[k])
        for k in ("cover","width","ae","interval_score"):
            r[k]=float(r[k])
    observed=summarize(rows)
    expected=json.loads((path/"summary.json").read_text())["results"]
    if observed!=expected:
        raise AssertionError("archived complete-sign summary mismatch")
    return dict(rows=len(rows),reports=len(observed),summary_matches=True)


def run(legacy):
    import torch
    from pmsd.synthetic import predict
    torch.set_num_threads(3)
    torch.use_deterministic_algorithms(True)
    if torch.version.cuda is not None:
        raise ValueError("CPU-only Torch build expected")
    complete=archive_check(legacy)
    result=[]
    for informative in (True,False):
        world="informative" if informative else "null"
        train=fixture("train",111,240,informative)
        cal=fixture("cal",222,80,informative)
        eva=fixture("eval",333,120,informative,True)
        pset={k:[(x["person"],x["day"],x["key"]) for x in p.inventory]
              for k,p in (("train",train),("cal",cal),("eval",eva))}
        check_split(pset)
        days=sorted({x["day"] for x in eva.inventory})
        ctl={name:descriptions(endpoint_arm(eva,train,cal,name),eva,days)
             for name in ("nearest_neighbor","interpolation")}
        assert all(abs(v["delta_abs_error_m"])<1e-12 and abs(v["delta_coverage_pp"])<1e-12 for d in ctl.values() for v in d.values())
        for seed in (11,29,47):
            groups={}; meta={}
            for kind in ("transformer","bigru"):
                m=fit(kind,seed,train)
                ph=predict(m,torch.from_numpy(cal.x))
                c=n3cal(positions(ph,cal),cal)
                ep=predict(m,torch.from_numpy(eva.x))
                base=predict(m,torch.from_numpy(eva.reveal_baselines))[:,1]
                q=np.array([ix["indices"][0] for ix in eva.inventory])
                assert np.allclose(ep[q,1],base,rtol=0,atol=3e-6)
                pos=positions(ep,eva,c["exact"]["adjustment"])
                for s in (-1,1):
                    groups[f"{kind}/{s:+}"]=by_side(pos,eva,s)
                fa=predict(m,torch.from_numpy(eva.reveals))[:,1]
                error=np.abs(base-eva.reveal_truth)
                changed=np.abs(fa-eva.reveal_truth)-error
                meta[kind]=dict(params=sum(p.numel() for p in m.parameters()),calibration=c,
                    legacy_pad_sensitivity=descriptions(positions(ep,eva,c["legacy"]["adjustment"]),eva,days),
                    sparse_descriptive=sparse_description(pos,eva),
                    reveal=dict(n=len(changed),baseline_mae_m=float(error.mean()),mae_change_m=float(changed.mean()),
                                median_ae_change_m=float(np.median(changed)),improved=int((changed<0).sum())))
            stamps=infer(site_days={"constructed":days},family={k:"constructed" for k in groups},cells=groups,
               eligible_for_inference={k:True for k in groups},min_days=10,min_tail_draws=5,seed=812)
            for cell in stamps["reports"].values():
                b=cell["bounds"]
                cell["s9_fixture_decision"]=s9(Bounds(*(b[k] for k in (
                    "delta_c","delta_e","w_offset","e_offset","cross_product"))) if b is not None else Bounds(),**THRESHOLD)
            result.append(dict(seed=seed,world=world,metadata=meta,endpoint_negative_controls=ctl,day_path=stamps))
            print(world,seed,"completed",flush=True)
    return dict(scope="constructed mechanism software test only",archived_r02=complete,runs=result,
                torch=torch.__version__,thresholds=THRESHOLD,num_train_cal_eval=[240,80,120],
                eligibility_counts_by_panel=[dict(Counter(
                    "+-" if len({1 if k>0 else -1 for k in v["indices"] if isinstance(k,int) and k})==2
                    else "+" if any(isinstance(k,int) and k>0 for k in v["indices"]) else "-"
                    for v in p.inventory)) for p in (train,cal,eva)])


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--out",type=Path,required=True)
    a.add_argument("--legacy",type=Path,default=Path("results/round02_synthetic"))
    v=a.parse_args()
    v.out.write_text(json.dumps(run(v.legacy),indent=2,sort_keys=True,allow_nan=False)+"\n")
