"""S6 calibrated interval and endpoint primitives; S9 bound decision."""
from dataclasses import dataclass
from fractions import Fraction
from math import isfinite
from typing import Optional

import numpy as np


def quantile(points, probability):
    """Exact inverse weighted empirical CDF for positive rational weights."""
    p=Fraction(str(probability))
    points=sorted((float(v),Fraction(w)) for v,w in points)
    if not 0<p<=1 or not points or any(not isfinite(v) or w<=0 for v,w in points):
        raise ValueError("invalid empirical quantile input")
    need=p*sum(w for _,w in points)
    have=0
    for v,w in points:
        have+=w
        if have>=need:
            return v
    raise AssertionError("unreachable quantile")


def nonconf(bounds, truth):
    l,m,u=map(float,bounds)
    if not all(isfinite(x) for x in (l,m,u,truth)) or not l<=m<=u:
        raise ValueError("invalid predictions")
    return max(0.,l-truth,truth-u)


def calibration(trips, alpha=.10, *, legacy_equal_trip=False):
    """trips: (truth, synchronized bounds, {signed nonzero k: offset bounds})."""
    if not 0<alpha<1:
        raise ValueError("invalid alpha")
    weighted=[]
    ntrips=nside=0
    for truth, sync, off in trips:
        groups={}
        for k,b in sorted(off.items()):
            if not isinstance(k,int) or k==0:
                raise ValueError("offset must be a signed nonzero integer")
            groups.setdefault(1 if k>0 else -1,[]).append(nonconf(b,truth))
        if not groups:
            continue
        ntrips+=1
        nside+=len(groups)
        w=Fraction(1,2*(len(groups) if legacy_equal_trip else 1))
        for r in groups.values():
            weighted.append((nonconf(sync,truth),w))
            weighted.extend((x,w/len(r)) for x in r)
    return dict(adjustment=quantile(weighted,1-Fraction(str(alpha))) if weighted else None,
                supported_trips=ntrips,supported_trip_sides=nside)


@dataclass(frozen=True)
class EndpointKNN:
    mean: tuple
    sd: tuple
    ids: tuple
    keys: tuple
    targets: tuple
    k: int

    @classmethod
    def fit(cls, training, k):
        """Training records are (stable normalized ID, chord m, seconds, target m)."""
        rows=sorted(training,key=lambda r:r[0])
        if not 1<=k<=len(rows) or len(set(r[0] for r in rows))!=len(rows):
            raise ValueError("invalid source IDs or neighbor count")
        x=np.array([r[1:3] for r in rows],float)
        y=tuple(float(r[3]) for r in rows)
        if not np.isfinite(x).all() or not all(map(isfinite,y)) or np.any(x<=0):
            raise ValueError("invalid endpoint records")
        means=x.mean(axis=0); sd=x.std(axis=0); active=sd>0
        keys=tuple(map(tuple,(x[:,active]-means[active])/sd[active]))
        return cls(tuple(means),tuple(sd),tuple(r[0] for r in rows),keys,y,k)

    def predict(self,chord,time,alpha=.10):
        if chord<=0 or time<=0 or not all(map(isfinite,(chord,time))) or not 0<alpha<1:
            raise ValueError("invalid endpoint query")
        x=tuple((v-m)/s for v,m,s in zip((chord,time),self.mean,self.sd) if s>0)
        rank=sorted(range(len(self.keys)),key=lambda j:(sum((a-b)**2 for a,b in zip(self.keys[j],x)),self.ids[j]))
        points=[(self.targets[j],1) for j in rank[:self.k]]
        return interval_quantiles(points,alpha)


def interval_quantiles(points,alpha):
    a=Fraction(str(alpha))/2
    return tuple(quantile(points,p) for p in (a,Fraction(1,2),1-a))


def interpolation_residuals(calibration_rows,alpha=.10):
    """One (unique stable ID, chord m, target m) per source-calibration trip."""
    rows=list(calibration_rows)
    if len(set(r[0] for r in rows))!=len(rows) or not 0<alpha<1:
        raise ValueError("duplicate calibration trip or invalid alpha")
    if any(not isfinite(c) or c<=0 for _,c,_ in rows):
        raise ValueError("invalid chord")
    return interval_quantiles([(y-c/2,1) for _,c,y in rows],alpha) if rows else None


@dataclass(frozen=True)
class Bounds:
    delta_c: Optional[tuple] = None
    delta_e: Optional[tuple] = None
    w_offset: Optional[tuple] = None
    e_offset: Optional[tuple] = None
    cross_product: Optional[tuple] = None


def s9(bounds,*,eps_c,eps_e,w_floor,e_floor):
    """Consumes valid simultaneous bounds; does not generate inference."""
    if not all(map(isfinite,(eps_c,eps_e,w_floor,e_floor))) or min(eps_c,w_floor,e_floor)<=0 or eps_e<0:
        raise ValueError("invalid predeclared decision thresholds")
    for b in (bounds.delta_c,bounds.delta_e,bounds.w_offset,bounds.e_offset,bounds.cross_product):
        if b is not None and (len(b)!=2 or not all(map(isfinite,b)) or b[0]>b[1]):
            raise ValueError("invalid interval")
    if bounds.delta_c is None:
        return "inconclusive"
    if bounds.delta_c[0]>-eps_c:
        return "meaningful_coverage_drop_falsified"
    if (bounds.delta_c[1]<-eps_c and
        all(x is not None for x in (bounds.delta_e,bounds.w_offset,bounds.e_offset,bounds.cross_product)) and
        bounds.delta_e[0]>eps_e and bounds.w_offset[0]>w_floor and bounds.e_offset[0]>e_floor and bounds.cross_product[1]<0):
        return "joint_prediction_supported"
    return "inconclusive"


def demo():
    low=(0,0,0); high=(10,10,10)
    trips=[(0,low,{1:low}) for _ in range(9)]+[(0,high,{-1:high,1:high})]
    return dict(scope="synthetic numerical contract, not a field/model result",
                mixed_sign_calibration_exact=calibration(trips),
                mixed_sign_calibration_legacy=calibration(trips,legacy_equal_trip=True))


if __name__=="__main__":
    import json
    print(json.dumps(demo(),indent=2,sort_keys=True))
