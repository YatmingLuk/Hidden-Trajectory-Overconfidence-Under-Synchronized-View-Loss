"""Exact, mask-conditioned Gaussian uncertainty for a PMSD toy bridge."""
import argparse
import json
from math import erf, erfc, exp, log2, pi, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np

from pmsd.map_pilot import ALPHA, D, G, K, MASKS, W

N=24
RHOS=(-.4,0.,.7)
NAMES=("uniform","adversarial_precision")
MONTE_CARLO_N=200000
SEED=2026120901
A_SD=.8
STEP_SD=.45
TARGET=(np.arange(N)<G.q).astype(float)
A=(np.arange(N)[None,:]<D[:,None]).astype(float)
B=np.eye(N)[D]
# Orthonormal basis for the bridge's zero-sum subspace.
Q=np.linalg.qr(np.ones((N,1)),mode="complete")[0][:,1:]
SIGN_KEYS=[(0,),tuple(int(k) for k in K if k<0),tuple(int(k) for k in K if k>0)]


def prior(rho):
    jj=np.arange(N)
    k=STEP_SD**2*rho**np.abs(jj[:,None]-jj[None,:])
    row=k.sum(axis=1)
    return k,k-np.outer(row,row)/row.sum()


def noise(profile):
    if profile=="uniform":
        return np.full(len(D),.5)
    if profile=="adversarial_precision":
        return np.where(np.isin(D,W),8.,.1)
    raise ValueError("unregistered noise profile")


def posterior(cov,k,b_sd,informative):
    a=~np.isin(D,W)
    b=~np.isin(D,MASKS[k])
    qix=np.flatnonzero(D==G.q)[0]
    if np.sum(~a)!=10 or np.sum(~b)!=10 or a[qix] or b[qix]:
        raise AssertionError("mask contract invalid")
    h=np.vstack((A[a], B[b]))
    s=np.r_[np.full(a.sum(),A_SD),b_sd[b]]
    vv=h@cov@h.T+np.diag(s*s)
    gt=h@(cov@TARGET)
    if not informative:
        # Marginal B covariance unchanged; cross-view and target dependence are zero.
        vv[:a.sum(),a.sum():]=0
        vv[a.sum():,:a.sum()]=0
        gt[a.sum():]=0
    beta=np.linalg.solve(vv,gt)
    var=float(TARGET@cov@TARGET-gt@beta)
    h2=h if informative else h[:a.sum()]
    h2=h2@Q
    sd2=s if informative else s[:a.sum()]
    gram=(h2/sd2[:,None]).T@(h2/sd2[:,None])
    post_prec=np.linalg.inv(Q.T@cov@Q)+gram
    target=Q.T@TARGET
    alt=float(target@np.linalg.solve(post_prec,target))
    if var<=0 or abs(var-alt)>1e-10:
        raise AssertionError("variance identity failed")
    if not informative and np.any(beta[a.sum():]!=0):
        raise AssertionError("null B altered the posterior center")
    return a,b,beta,var,alt


def statistics(sd,r):
    z=r/sd
    phi=exp(-.5*z*z)/sqrt(2*pi)
    tail=.5*erfc(z/sqrt(2))
    return np.array([erf(z/sqrt(2)),2*r,sd*sqrt(2/pi),2*r+4/ALPHA*(sd*phi-r*tail)])


def pooled_radius(sd):
    lo,hi=0.,8.*max(sd.values())
    for _ in range(80):
        r=(lo+hi)/2
        m=np.mean([np.mean([erf(r/sd[k]/sqrt(2)) for k in group]) for group in SIGN_KEYS])
        if m<1-ALPHA:
            lo=r
        else:
            hi=r
    return (lo+hi)/2


def simulate(cov,coefs,x,xx,eps_a,eps_b,bs,informative):
    truth=x@TARGET
    av=x@A.T+eps_a*A_SD
    bv=(x if informative else xx)@B.T+eps_b*bs
    prior_var=float(TARGET@cov@TARGET)
    sd={k:sqrt(z[-2]) for k,z in coefs.items()}
    fixed=pooled_radius(sd)
    z95=NormalDist().inv_cdf(1-ALPHA/2)
    rows={}
    for k,(ia,ib,beta,var,alt) in coefs.items():
        obs=np.concatenate((av[:,ia],bv[:,ib]),axis=1)
        err=np.abs(obs@beta-truth)
        predictions={}
        for name,rad in (("oracle",z95*sd[k]),("pooled",fixed)):
            exact=statistics(sd[k],rad)
            mc=np.array([np.mean(err<=rad),2*rad,err.mean(),2*rad+2/ALPHA*np.maximum(err-rad,0).mean()])
            if abs(exact[0]-mc[0])>=.006 or abs(exact[2]-mc[2])/exact[2]>=.02:
                raise AssertionError(f"Monte Carlo tolerance exceeded at {k}, {name}")
            predictions[name]=dict(exact=exact.tolist(),mc=mc.tolist())
        rows[k]=dict(posterior_variance_m2=var,precision_variance_m2=alt,
                     target_information_bits=.5*log2(prior_var/var),metrics=predictions)
    group_means=[]
    for group in SIGN_KEYS:
        group_means.append(dict(variance_m2=np.mean([rows[k]["posterior_variance_m2"] for k in group]),
            mean_information_bits=np.mean([rows[k]["target_information_bits"] for k in group]),
            **{a:np.mean([rows[k]["metrics"][a]["exact"] for k in group],axis=0).tolist() for a in ("oracle","pooled")}))
    if not informative:
        matrix=np.asarray([rows[k]["metrics"]["pooled"]["exact"] for k in rows])
        if np.max(np.abs(matrix-matrix[0]))>1e-12:
            raise AssertionError("null-world arm invariance failed")
    return dict(radius_pooled_m=fixed,prior_variance_m2=prior_var,offsets=rows,group_means=group_means)


def run():
    out={}
    for rho,st in zip(RHOS,np.random.SeedSequence(SEED).spawn(len(RHOS))):
        k,cov=prior(rho)
        l=np.linalg.cholesky(k)
        c=k.sum(axis=1)/k.sum()
        rng=np.random.default_rng(st)
        def draw():
            zz=rng.standard_normal((MONTE_CARLO_N,N))@l.T
            z=zz-zz.sum(axis=1)[:,None]*c
            if np.max(np.abs(z.sum(axis=1)))>1e-12:
                raise AssertionError("bridge closure failed")
            return z
        x,xx=draw(),draw()
        ea,eb=(rng.standard_normal((MONTE_CARLO_N,len(D))) for _ in range(2))
        for profile in NAMES:
            bs=noise(profile)
            for informative in (True,False):
                cf={int(j):posterior(cov,int(j),bs,informative) for j in K}
                out[f"{rho:+g}/{profile}/"+("informative" if informative else "null")]=simulate(
                    cov,cf,x,xx,ea,eb,bs,informative)
    return dict(scope="Prespecified Gaussian model only, no map or field evidence",
                monte_carlo_n_per_condition=MONTE_CARLO_N,seed=SEED,rho_values=RHOS,
                sign_groups=SIGN_KEYS,metrics=["coverage","width_m","abs_error_m","interval_score_m"],
                groups=out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(),allow_nan=False,separators=(",",":"))+"\n")

if __name__=="__main__":
    main()
