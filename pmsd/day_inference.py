"""S7 site-block inference; the caller must certify frozen and independently scored inputs."""
from dataclasses import dataclass
from math import isfinite

import numpy as np

from pmsd.design import paired_score

METRICS=("c_sync","w_sync","e_sync","c_offset","w_offset","e_offset",
         "delta_c","delta_w","delta_e","nominal_delta_sync","nominal_delta_offset","cross_product")


@dataclass(frozen=True)
class Trip:
    identity: str
    person: str
    day: str
    truth: float
    sync: tuple
    offsets: tuple  # tuple of (signed k, interval); one sign in reporting cell


def values(x, target):
    x=np.asarray(x,dtype=float)
    c,w,e,co,wo,eo=np.moveaxis(x,-1,0)
    return np.stack((c,w,e,co,wo,eo,c-co,w-wo,e-eo,c-target,co-target,w*eo-wo*e),axis=-1)


def summary_by_day(records,days,alpha):
    day_index={d:j for j,d in enumerate(days)}
    sums=np.zeros((len(days),6))
    counts=np.zeros(len(days),dtype=np.int64)
    seen=set()
    common_sign=None
    for t in sorted(records,key=lambda row:row.identity):
        if t.day not in day_index or not t.identity or not t.person or t.identity in seen or not t.offsets:
            raise ValueError("invalid trip, day, or empty offset support")
        seen.add(t.identity)
        ks=[k for k,_ in t.offsets]
        if any(not isinstance(k,int) or not k for k in ks) or len(set(ks))!=len(ks):
            raise ValueError("duplicate or invalid signed offsets")
        sign=1 if ks[0]>0 else -1
        if any(k*sign<0 for k in ks) or common_sign not in (sign,None):
            raise ValueError("mixed offset signs in one reporting cell")
        common_sign=sign
        a=paired_score(t.sync,t.truth,alpha)[:3]
        b=np.mean([paired_score(v,t.truth,alpha)[:3] for _,v in t.offsets],axis=0)
        j=day_index[t.day]
        sums[j]+=(*a,*b)
        counts[j]+=1
    return sums,counts


def infer(*, site_days, family, cells, eligible_for_inference, min_days, min_tail_draws,
          seed, alpha=.10, gamma=.05, replicates=20000):
    """family: mapping of all fixed reporting cell IDs to sites.

    cells: mapping cell IDs to iterables of independently referenced Trip.
    eligible_for_inference: explicit per-cell upstream validity, withheld by default.
    min_days and min_tail_draws are pilot-frozen at caller, not fitted here.
    """
    if (replicates<20000 or min_days<2 or min_tail_draws<1 or
            not 0<alpha<1 or not 0<gamma<1 or not family):
        raise ValueError("invalid inference configuration")
    if set(cells)-set(family) or set(eligible_for_inference)-set(family) or not set(family.values())<=set(site_days):
        raise ValueError("report or validity entry outside frozen family")
    site_days={s:tuple(sorted(ds)) for s,ds in site_days.items()}
    if any(not ds or len(ds)!=len(set(ds)) for ds in site_days.values()):
        raise ValueError("empty or duplicate day in prespecified site frame")
    prepared={c:tuple(rows) for c,rows in cells.items()}
    mapping={}
    for c,rows in prepared.items():
        for t in rows:
            tag=family[c],t.day
            if mapping.setdefault(t.person,tag)!=tag:
                raise ValueError("evaluation participant contributes more than one site/day")
    rng=np.random.default_rng(seed)
    draws={}
    for site,days in sorted(site_days.items()):
        n=len(days)
        draws[site]=rng.multinomial(n,np.full(n,1/n),size=replicates)
    m=len(family)*len(METRICS)
    tail=gamma/(2*m)
    result={}
    for c,site in sorted(family.items()):
        sums,counts=summary_by_day(prepared.get(c,()),site_days[site],alpha)
        n=int(counts.sum()); days=int(np.sum(counts>0))
        desc=dict(zip(METRICS,map(float,values(sums.sum(axis=0)/n,1-alpha)))) if n else None
        den=draws[site]@counts
        empty=int(np.sum(den==0))
        reasons=[]
        if not n:
            reasons.append("no_pairs")
        if not eligible_for_inference.get(c,False):
            reasons.append("upstream_validity_unavailable")
        if days<min_days:
            reasons.append("insufficient_days")
        if empty:
            reasons.append("empty_resample")
        if replicates*tail<min_tail_draws:
            reasons.append("insufficient_family_tail_resolution")
        bounds=None
        if not reasons:
            d=values((draws[site]@sums)/den[:,None],1-alpha)
            lo,hi=np.quantile(d,[tail,1-tail],axis=0,method="inverted_cdf")
            if not np.isfinite(lo).all() or not np.isfinite(hi).all():
                raise ValueError("nonfinite resampled score")
            bounds={k:(float(lo[j]),float(hi[j])) for j,k in enumerate(METRICS)}
        result[c]=dict(trips=n, supported_days=days, frame_days=len(site_days[site]),
                       empty_resamples=empty, estimates=desc, bounds=bounds, unavailable_reasons=reasons)
    return dict(family_intervals=m, tail=tail, replicates=replicates, reports=result)
