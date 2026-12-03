"""Integer time-grid PMSD. Masks identify cells, before any value aggregation."""
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite
from random import Random
from fractions import Fraction

@dataclass(frozen=True)
class Grid:
    start_ns: int
    end_ns: int
    step_ns: int
    def __post_init__(self):
        if self.step_ns <= 0 or self.end_ns <= self.start_ns:
            raise ValueError("bad bounds")
    def index(self, time_ns):
        return (time_ns - self.start_ns) // self.step_ns
    @property
    def q(self):
        return (self.end_ns - self.start_ns) // (2 * self.step_ns)
    @property
    def domain(self):
        return tuple(range(1, (self.end_ns-self.start_ns-1)//self.step_ns))

def bin_stream(grid, rows, dim):
    out = {i: [] for i in grid.domain}
    for t, values in rows:
        j = grid.index(t)
        if j in out:
            if len(values) != dim or not all(isfinite(x) for x in values):
                raise ValueError("invalid raw observation")
            out[j].append(tuple(values))
    return out

def block(grid, length):
    if length < 1: raise ValueError("invalid block length")
    ds = grid.domain
    if not ds: return ()
    starts = [s for s in ds if s <= grid.q < s+length and s+length-1<=ds[-1]]
    if not starts: return ()
    s = min(starts, key=lambda s: (abs(2*s+length-1 - 2*grid.q),s))
    return tuple(range(s,s+length))

def budget(view, indices):
    n = [len(view[j]) for j in indices]
    return sum(n), sum(x>0 for x in n)

def offsets(grid, w, b):
    if not w: return {}
    need = budget(b,w); base = set(w)
    shifts = {}
    for s in grid.domain:
        t = tuple(range(s,s+len(w)))
        k = s-w[0]
        if not k or t[-1] > grid.domain[-1] or grid.q not in t: continue
        if budget(b,t)!=need: continue
        u = sum(bool(b[j]) for j in base-set(t))
        if u <= 0: continue
        assert u == sum(bool(b[j]) for j in set(t)-base)
        shifts[k] = (t,u)
    return shifts

class SparseTooLarge(RuntimeError): pass

def sparse(grid, w, a, b, rng: Random, cap=150_000, rank=None):
    """Count/unrank legal (A mask, B mask) pairs, with q the only shared cell."""
    if not w or grid.q not in w: return 0, None
    ds = [j for j in grid.domain if j!=grid.q]
    if len(ds)>250: raise SparseTooLarge("cell cap")
    q=grid.q
    qa,qb=len(a[q]),len(b[q])
    ar,ac=budget(a,w); br,bc=budget(b,w)
    left=(ar-qa, ac-int(qa>0), br-qb, bc-int(qb>0))
    states=0
    def children(i,t):
        ar,ac,br,bc=t
        for code,rem in (
            ('-',t), ('A',(ar-len(a[ds[i]]),ac-1,br,bc)), ('B',(ar,ac,br-len(b[ds[i]]),bc-1))
        ):
            if code=='A' and not a[ds[i]] or code=='B' and not b[ds[i]]: continue
            if min(rem)>=0: yield code,rem
    @lru_cache(None)
    def count(i,t):
        nonlocal states
        states+=1
        if states>cap: raise SparseTooLarge("DP state cap")
        if i==len(ds): return int(not any(t))
        rem=len(ds)-i
        if t[1]+t[3]>rem or (t[0]<t[1]) or (t[2]<t[3]): return 0
        return sum(count(i+1,u) for _,u in children(i,t))
    total=count(0,left)
    if not total: return 0,None
    r=rng.randrange(total) if rank is None else rank
    if not 0 <= r < total: raise ValueError("rank out of support")
    ma,mb=[q],[q]
    for i,j in enumerate(ds):
        for code,u in children(i,left):
            n=count(i+1,u)
            if r>=n:
                r-=n
                continue
            if code=='A': ma.append(j)
            if code=='B': mb.append(j)
            left=u
            break
        else: raise AssertionError("unrank failed")
    assert not r and not any(left)
    return total,(tuple(sorted(ma)),tuple(sorted(mb)))

def payload(grid,a,b,ma,mb,dim_a=2,dim_b=2):
    """Each row: retained means, validity flags, signed relative time.
    Never interpolate, integrate, or globally normalize across raw missing cells."""
    def value(view,j,mask,n):
        selected = () if j in mask else view[j]
        return (tuple(sum(z[k] for z in selected)/len(selected) for k in range(n)),1) if selected else ((0.,)*n,0)
    ma,mb=set(ma),set(mb)
    return tuple((*x,*y,va,vb,(j-grid.q)/max(1,len(grid.domain))) for j in grid.domain
                 for (x,va),(y,vb) in [(value(a,j,ma,dim_a),value(b,j,mb,dim_b))])

def paired_score(pred,truth,alpha=.1):
    l,m,u=pred
    if not (0<alpha<1 and all(isfinite(x) for x in (l,m,u,truth)) and l<=m<=u):
        raise ValueError("invalid scores")
    return (float(l<=truth<=u),u-l,abs(m-truth),u-l+2/alpha*(max(0,l-truth,truth-u)))

def ref_coverage_delta(sync,offset,ylo,yhi):
    if ylo>yhi: raise ValueError("invalid reference bound")
    l1,_,u1=sync; l2,_,u2=offset
    edges=sorted({Fraction(x) for x in (ylo,yhi,l1,u1,l2,u2) if ylo<=x<=yhi})
    points=edges+[(a+b)/2 for a,b in zip(edges,edges[1:])]
    scores=[int(l1<=x<=u1)-int(l2<=x<=u2) for x in points]
    return min(scores),max(scores)

def trip_weighted(d_by_trip):
    if not d_by_trip or any(not v for v in d_by_trip): raise ValueError("empty support")
    return tuple(sum(sum(v[j] for v in rows)/len(rows) for rows in d_by_trip)/len(d_by_trip)
                 for j in range(len(d_by_trip[0][0])))

def check_split(partitions):
    """Records: (participant ID, day, traversal ID); all three must be split-disjoint."""
    seen=[{}, {}, {}]
    for split,rows in partitions.items():
        for row in rows:
            if len(row)!=3 or any(x is None or x=='' for x in row):
                raise ValueError("unknown collection unit")
            for j,tag in enumerate(row):
                if seen[j].setdefault(tag,split)!=split:
                    raise ValueError(f"split overlap for group {j}")
