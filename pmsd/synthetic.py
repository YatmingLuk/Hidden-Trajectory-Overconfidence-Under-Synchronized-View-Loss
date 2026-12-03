"""CPU-only constructed mechanism and null worlds, not field evidence."""
import argparse, csv, hashlib, json, math, random, resource, time
from collections import defaultdict
from pathlib import Path
import numpy as np
import torch
from torch import nn
from pmsd.design import Grid, block, offsets, sparse, payload, paired_score

G=Grid(0,24_000_000_000,1_000_000_000)
W=block(G,10)
ALPHA=.1

def fixture(seed, n, informative):
    rng=np.random.default_rng(seed)
    day_groups=[]
    xs=[]; ys=[]; ties=[]; k_list=[]; manifest=[]
    for trip in range(n):
        sign=rng.choice([-1.,1.]); amp=4.0*sign
        length=rng.uniform(19.,27.); end=length
        t=np.arange(25,dtype=float)
        bump=np.where(np.abs(t-12)<4,(1-((t-12)/4)**2)**3,0)
        truth=length/2+amp
        # A is a noisy longitudinal position residual after subtracting shared endpoint interpolation.
        # B is an inertial-like acceleration channel computed analytically from the constructed truth,
        # or an independent nuisance in the null world. Neither uses a held-out reference in preprocessing.
        x=(t-12)/4
        acc=np.where(np.abs(t-12)<4,(-6+36*x*x-30*x**4)/16,0)*amp
        a={i:[(float(amp*bump[i]+rng.normal(0,.2)),)] for i in G.domain}
        b={i:[(float((acc[i] if informative else 0.)+rng.normal(0,.08)),)] for i in G.domain}
        os=offsets(G,W,b)
        count,sm=sparse(G,W,a,b,random.Random(seed*100000+trip))
        assert count and sm and len(os)>=2
        masks=[('sync',W,W,0),*[('offset',W,mb,k) for k,(mb,u) in os.items()],('sparse',*sm,0)]
        manifest.append({'trip':trip,'sparse_count':count,'sparse_a':sm[0],'sparse_b':sm[1],
                         'offsets':{str(k):{'b':mb,'restored':u} for k,(mb,u) in os.items()}})
        for arm,ma,mb,k in masks:
            x0=payload(G,a,b,ma,mb,1,1)
            if trip<2:
                aa={j:[(10000.,)] if j in ma else y for j,y in a.items()}
                bb={j:[(-10000.,)] if j in mb else y for j,y in b.items()}
                assert payload(G,aa,bb,ma,mb,1,1)==x0
            xs.append(x0)
            ys.append(truth-end/2)
            ties.append((trip,arm,k,end))
        day_groups.append(trip) # independent synthetic draws, not real dates
    return torch.tensor(xs,dtype=torch.float32),torch.tensor(ys,dtype=torch.float32),ties,manifest

class QuantileNet(nn.Module):
    def __init__(self,variant):
        super().__init__()
        d=24
        self.proj=nn.Linear(5,d)
        self.variant=variant
        self.encoder=nn.TransformerEncoderLayer(d,4,dim_feedforward=48,dropout=0.,batch_first=True) if variant=='transformer' else nn.GRU(d,d//2,batch_first=True,bidirectional=True)
        self.head=nn.Sequential(nn.Linear(2*d,24),nn.GELU(),nn.Linear(24,3))
    def forward(self,x):
        q=self.proj(x)
        z=self.encoder(q)
        if self.variant!='transformer': z=z[0]
        return self.head(torch.cat((z[:,G.domain.index(G.q)],z.mean(1)),1))

def predict(m,x,raw=False):
    m.eval()
    with torch.no_grad(): z=torch.cat([m(y).sort(1).values for y in x.split(256)]).numpy()
    return z

def calibration(z,y,rows):
    sides=defaultdict(lambda:defaultdict(list)); base={}
    for i,(trip,arm,k,_) in enumerate(rows):
        l,m,u=z[i]; r=max(0.,float(l-y[i]),float(y[i]-u))
        if arm=='sync': base[trip]=r
        if arm=='offset': sides[trip][1 if k>0 else -1].append(r)
    weighted=[]
    for trip,ss in sides.items():
        weighted.append((base[trip],.5))
        for ls in ss.values():
            weighted.extend([(r,.5/len(ss)/len(ls)) for r in ls])
    threshold=(1-ALPHA)*sum(x[1] for x in weighted)
    mass=0.
    for r,w in sorted(weighted):
        mass+=w
        if mass>=threshold:return r
    raise RuntimeError("no calibration quantile")

def score_predictions(model,seed,world,z,truth,rows,bump):
    records=[]
    for q,y,(trip,arm,k,end) in zip(z,truth,rows):
        p=np.asarray(q,dtype=float)+end/2
        p=p+[-bump,0,bump]; t=float(y)+end/2
        cover,width,error,interval=paired_score(p,t,ALPHA)
        records.append(dict(world=world,seed=seed,model=model,trip=trip,arm=arm,k=k,
                            lower=p[0],median=p[1],upper=p[2],truth=t,
                            cover=cover,width=width,ae=error,interval_score=interval))
    return records

def summarize(records):
    by=defaultdict(lambda:defaultdict(list))
    metrics=['cover','width','ae','interval_score']
    for r in records: by[(r['world'],r['seed'],r['model'],r['trip'])][r['arm']].append(r)
    groups=defaultdict(lambda:defaultdict(list))
    for (w,s,m,i),arms in by.items():
        for side in (-1,1):
            off=[r for r in arms['offset'] if r['k']*side>0]
            if not off: continue
            for key,a in [('sync',arms['sync']),('offset',off),('sparse',arms['sparse'])]:
                groups[(w,s,m,side)][key].append([float(np.mean([r[v] for r in a])) for v in metrics])
    result=[]
    for (w,s,m,side),arms in sorted(groups.items()):
        scores={a:dict(zip(metrics,map(float,np.mean(v,0)))) for a,v in arms.items()}
        diff={k:scores['sync'][k]-scores['offset'][k] for k in metrics}
        if m=='endpoint': assert all(x==0 for x in diff.values())
        result.append(dict(world=w,seed=s,model=m,k_side=side,n=len(arms['sync']),scores=scores,delta_sync_minus_offset=diff))
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True);p.add_argument('--epochs',type=int,default=12)
    p.add_argument('--threads',type=int,default=3);p.add_argument('--seeds',type=int,nargs='+',default=[11,29,47])
    p.add_argument('--sizes',type=int,nargs=3,default=[240,80,120])
    args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    torch.set_num_threads(args.threads);torch.use_deterministic_algorithms(True)
    torch.manual_seed(500); start=time.perf_counter()
    records=[]; runtimes=[]; manifest=None
    for seed in args.seeds:
        for world in ('informative','null'):
            train,cal,est=[fixture(n,args.sizes[i],world=='informative') for i,n in enumerate((111,222,333))]
            X,y,_,_=train; C,cy,cr,_=cal; Z,zy,zr,manifest=est
            truth=zy.numpy()
            endpoint=np.tile(np.quantile(cy.numpy(),[.05,.5,.95],method='inverted_cdf'),(len(zy),1))
            records+=score_predictions('endpoint',seed,world,endpoint,truth,zr,0)
            for kind in ('transformer','bigru'):
                torch.manual_seed(seed); t0=time.perf_counter(); m=QuantileNet(kind)
                opt=torch.optim.AdamW(m.parameters(),lr=.002)
                tau=torch.tensor([.05,.5,.95])
                for epoch in range(args.epochs):
                    m.train()
                    for ids in torch.randperm(len(X)).split(128):
                        opt.zero_grad()
                        err=y[ids,None]-m(X[ids])
                        loss=torch.maximum(tau*err,(tau-1)*err).mean()
                        loss.backward(); opt.step()
                adj=calibration(predict(m,C),cy.numpy(),cr)
                pred=predict(m,Z)
                assert np.isfinite(pred).all()
                records+=score_predictions(kind,seed,world,pred,truth,zr,adj)
                runtimes.append(dict(seed=seed,world=world,model=kind,seconds=round(time.perf_counter()-t0,3),calibration_pad_m=adj,
                                     params=sum(p.numel() for p in m.parameters())))
                print(seed,world,kind,runtimes[-1],flush=True)
    with (out/'paired_scores.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
    report=dict(status='synthetic_software_and_training_only',epochs=args.epochs,seeds=args.seeds,threads=args.threads,
                split_seed=[111,222,333],split_trips=args.sizes,torch=torch.__version__,grid=list(G.domain),W=W,
                q=G.q,nominal=.9,results=summarize(records),runs=runtimes,
                wall_seconds=round(time.perf_counter()-start,3),peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'mask_examples.json').write_text(json.dumps(manifest[:3],indent=2)+'\n')
if __name__=='__main__': main()
