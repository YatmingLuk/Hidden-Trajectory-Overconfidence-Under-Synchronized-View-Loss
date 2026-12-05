"""F116A: learned probability readout on source-only data and known-law control."""
import argparse, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from pmsd.design import Grid, block, offsets
from scripts.vienna_score import NS, nearest, setup, target

WALKS=("13","24","33")
def fit(X,y,w=None,penalty=.025):
    X=np.asarray(X,float); y=np.asarray(y,float)
    w=np.ones(len(y))/len(y) if w is None else np.asarray(w)/sum(w)
    mu,sd=X.mean(0),X.std(0); sd[sd<1e-10]=1.
    Z=(X-mu)/sd;Z=np.c_[np.ones(len(Z)),Z]
    def fun(b):
        t=Z@b
        return w@(np.logaddexp(0,t)-y*t)+penalty/2*(b[1:]@b[1:])
    def jac(b):
        return Z.T@(w*(expit(Z@b)-y))+penalty*np.r_[0,b[1:]]
    res=minimize(fun,np.zeros(Z.shape[1]),jac=jac,method="L-BFGS-B",
                 bounds=[(-8,8)]+[(None,None)]*(Z.shape[1]-1),options=dict(ftol=1e-12))
    assert res.success
    return lambda x:expit(np.c_[np.ones(len(x)),(np.asarray(x)-mu)/sd]@res.x)

def sample(root,n):
    g,a,r,pe,re,acc,_,dual,_,frame=setup(root,n)
    assert frame["pass"]
    out=[]
    for s in sorted(dual):
        gr=Grid(s,s+24*NS,NS);tm=s+12*NS
        ia,ib=(nearest(g,int(t)) for t in (s,s+24*NS))
        if ia is None or ib is None:
            continue
        orig=pe[ia];v=pe[ib]-orig;L=np.linalg.norm(v)
        if L<2:continue
        axis=v/L
        A={j:(pe[(g>=s+j*NS)&(g<s+(j+1)*NS)]-orig)@axis-j/24*L for j in gr.domain}
        B={j:np.linalg.norm(acc[(a>=s+j*NS)&(a<s+(j+1)*NS)],axis=1) for j in gr.domain}
        w=set(block(gr,10)); ks=offsets(gr,tuple(sorted(w)),{j: B[j].tolist() for j in B})
        mag=min(k for k in ks if k>0 and -k in ks)
        def stat(xs):
            return [math.log1p(sum(len(x) for x in xs)),
                    float(np.mean([np.std(x) for x in xs if len(x)])) if any(len(x) for x in xs) else 0.]
        def ap(side):
            z=[A[j] for j in gr.domain if j not in w and side*(j-gr.q)>0 and len(A[j])]
            return float(np.median(np.concatenate(z))) if z else 0.
        yy=float(target(r,re,tm,orig,axis)-L/2 <= 0)
        pairs={}
        for k in (-mag,mag):
            v=set(ks[k][0]); h=w|v; assert gr.q in w&v and len(w)==len(v)
            e0=[L/24,ap(-1),ap(1)]+sum([stat([B[j] for j in gr.domain if j not in h and side*(j-gr.q)>0]) for side in (-1,1)],[])
            def feat(js):
                return np.r_[e0,stat([B[j] for j in sorted(js)]),int(bool(js))]
            assert sum(len(B[j]) for j in w-v)==sum(len(B[j]) for j in v-w)>0
            pairs[k]=np.stack([feat(()),feat(v-w),feat(w-v)])
        out.append(dict(y=yy,speed=L/24,pairs=pairs))
    return out

def summarize(rec):
    out={}
    for sign in (-1,1):
        for arm in (1,2):
            sel=[x for x in rec if x["sign"]==sign]
            def group(sub):
                if not sub:return None
                p=np.array([x["prob"] for x in sub]);y=np.array([x["y"] for x in sub])
                return dict(n=len(y),event_fraction=float(y.mean()),coarse_mean=float(p[:,0].mean()),
                    rich_mean=float(p[:,arm].mean()),mean_revision=float((p[:,arm]-p[:,0]).mean()),
                    coarse_brier=float(np.mean((p[:,0]-y)**2)),rich_brier=float(np.mean((p[:,arm]-y)**2)))
            out[f"{sign}/{['','sync','offset'][arm]}"]={k:group([x for x in sel if k=='all' or x['context']==k])
                for k in ("all","below_fit_speed_median","at_or_above_fit_speed_median")}
    return out

def real(root):
    all_walks={n:sample(root,n) for n in WALKS}
    assert all(all_walks.values())
    models={}
    for hold in WALKS:
        train=[a for n in WALKS if n!=hold for a in all_walks[n]]
        cut=float(np.median([x["speed"] for x in train]));X,Y,W=[],[],[]
        for n in WALKS:
            if n==hold: continue
            for e in all_walks[n]:
                for z in e["pairs"].values():
                    X.extend(z); Y.extend([e["y"]]*3);W.extend([1/len(all_walks[n])]*3)
        p=fit(X,Y,W)
        rr=[dict(sign=int(np.sign(k)),context="at_or_above_fit_speed_median" if x["speed"]>=cut else "below_fit_speed_median",
                 y=x["y"],prob=p(v).tolist()) for x in all_walks[hold] for k,v in x["pairs"].items()]
        models[hold]=dict(n_fit_walks=2,n_fit_windows=len(train),n_eval_windows=len(all_walks[hold]),
                    fit_speed_median_mps=cut, groups=summarize(rr))
    return models

def control():
    rng=np.random.default_rng(45116)
    def draws(n):
        C=np.tile([0,1],n//2);R=rng.integers(0,2,n)
        p=np.where(C==0,.7,.3)+(2*R-1)*.1
        Y=(rng.random(n)<p).astype(float)
        return C,R,Y
    c,r,y=draws(24000);d,s,z=draws(24000)
    rich=fit(np.c_[c,r,c*r],y,penalty=.00001)(np.c_[d,s,d*s])
    coarse=fit(c[:,None],y,penalty=.00001)(d[:,None])
    blind=fit(np.ones((len(c),1)),y,penalty=.00001)(np.ones((len(d),1)))
    out={}
    for name,p in (("aligned",coarse),("context_blind",blind)):
        out[name]={str(k):float(np.mean((rich-p)[d==k])) for k in (0,1)}
        out[name]["pooled"]=float(np.mean(rich-p))
        out[name]["coarse_brier"]=float(np.mean((p-z)**2))
    out["rich_brier"]=float(np.mean((rich-z)**2))
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("source",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    data=dict(scope="source-only: two training rigs, one left out per fit; no prospective holdout",source_walks=real(a.source),learned_control=control())
    a.output.write_text(json.dumps(data,sort_keys=True,separators=(",",":"))+"\n")
if __name__=="__main__":main()

