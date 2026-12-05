"""F150: freeze / score matched-width forecast packets, without fitting."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from statistics import mean

ROOT=Path(__file__).resolve().parents[2]
R=ROOT/"results/pedroam_calibration"
PINS={"F106_retained_interval.json":"73c0480fadfaab94e3d5275f7aa32e4d1382fc6f5b14a9806307610fd772c386",
      "F47_three_block_calibration.json":"00b662ac47055ef40be5042b600a5d358ba8bb4332624c1fce4d2466197e0546"}
DOMAIN=tuple(range(1,23))
W=set(range(7,17))
Q=12
METRICS=("coverage","coverage_minus_90","width_m","mae_m","interval_score_m","miss_penalty_m")

def sha(p): return sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_bytes())
def write(p,data):
    with p.open("x") as f:
        f.write(json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+"\n")
def fmt(x): return dict(zip(METRICS,x))

def registry():
    assert all(sha(R/k)==v for k,v in PINS.items())
    c=read(R/"F106_retained_interval.json")
    rr=[c[x] for x in ("retained_radius_m","endpoint_radius_m")]
    assert rr==[10.201514622462765,13.05064832589596]
    state={}
    for v in read(R/"F47_three_block_calibration.json")["results"]:
        key=f"{v['architecture']}/{v['recipe']}/{v['seed']}"
        assert key not in state and v["s1_p04_pad_m"]>=0
        state[key]=(v["state_sha256"],v["s1_p04_pad_m"])
    assert len(state)==12
    return rr,state

def digest_field(v):
    return isinstance(v,str) and len(v)==64 and all(c in "0123456789abcdef" for c in v)

def allowed(b):
    def budget(cells):
        ns=[b[j-1] for j in cells]
        return sum(ns),sum(n>0 for n in ns)
    hit=[]
    for k in (*range(-4,0),*range(1,5)):
        j={i+k for i in W}
        if j<=set(DOMAIN) and Q in j and budget(j)==budget(W) and budget(W-j)[1]>0:
            hit.append(k)
    return {k for k in hit if -k in hit}

def validate(path):
    rad,reg=registry()
    d=read(path)
    assert d["kind"] in ("synthetic_smoke","new_independent_handheld_walk")
    assert all(isinstance(d[k],str) and d[k].strip() for k in (
        "walk_id","admission_witness","clock_witness","reference_frame","inference_witness"))
    assert all(digest_field(d[k]) for k in ("sealed_targets_sha256","native_witness_sha256"))
    assert d["states"]=={k:v[0] for k,v in reg.items()}
    ids=set()
    spans=[]
    for w in d["windows"]:
        assert isinstance(w["id"],str) and w["id"] not in ids
        ids.add(w["id"])
        s=w["start_ns"]
        assert type(s) is int and w["midpoint_ns"]==s+12_000_000_000
        spans.append(s)
        a,b=w["a_counts"],w["b_counts"]
        assert all(len(v)==22 and all(type(n) is int and n>=0 for n in v) for v in (a,b))
        assert a[Q-1]>0 and b[Q-1]>0
        k=allowed(b)
        assert k
        observed=w["retained_a_detrended_m"]
        assert observed.keys()=={str(j) for j in DOMAIN if j not in W and a[j-1]>0}
        assert all(isfinite(x) for x in observed.values())
        assert any(int(i)<Q for i in observed) and any(int(i)>Q for i in observed)
        assert isfinite(w["phone_chord_m"]) and w["phone_chord_m"]>=2
        p=w["raw_absolute_quantiles_m"]
        assert p.keys()==reg.keys()
        for arm in p.values():
            assert arm.keys()=={"0",*(str(j) for j in k)}
            for lo,m,hi in arm.values():
                assert all(isfinite(x) for x in (lo,m,hi)) and lo<=m<=hi
    assert all(y-x>=24_000_000_000 for x,y in zip(sorted(spans),sorted(spans)[1:]))
    return d,rad,reg

def freeze(path):
    d,_,_=validate(path)
    return dict(forecast_sha256=sha(path),expected_targets_sha256=d["sealed_targets_sha256"],
        runner_sha256=sha(Path(__file__)),source_pins=PINS,kind=d["kind"],walk_id=d["walk_id"],
        windows=len(d["windows"]))

def at_radius(c,r): return (c-r,c,c+r)

def score(v,y,canonical_width=None):
    lo,m,hi=v
    w=hi-lo
    if canonical_width is not None:
        assert abs(w-canonical_width)<1e-10
        w=canonical_width
    cover=float(lo<=y<=hi)
    miss=20*max(lo-y,0.,y-hi)
    return (cover,cover-.9,w,abs(y-m),w+miss,miss)

def avg(rows): return tuple(map(mean,zip(*rows)))

def summarize(path,lock_path,expected,target_path):
    assert sha(lock_path)==expected
    assert read(lock_path)==freeze(path),"forecast packet changed"
    d,(rad,er),reg=validate(path)
    assert sha(target_path)==d["sealed_targets_sha256"],"sealed target digest mismatch"
    target=read(target_path)
    assert target["walk_id"]==d["walk_id"]
    y=target["by_window"]
    assert set(y)=={w["id"] for w in d["windows"]}
    cells=defaultdict(list)
    support=defaultdict(list)
    for w in d["windows"]:
        z=y[w["id"]]
        assert z["midpoint_ns"]==w["midpoint_ns"] and isfinite(z["projected_m"])
        obs={int(k):v for k,v in w["retained_a_detrended_m"].items()}
        i=max(x for x in obs if x<Q); j=min(x for x in obs if x>Q)
        ec=w["phone_chord_m"]/2
        rc=ec+(obs[i]*(j-Q)+obs[j]*(Q-i))/(j-i)
        t=z["projected_m"]
        raw=w["raw_absolute_quantiles_m"]
        for sign,name in [(-1,"earlier"),(1,"later")]:
            ks=[k for k in sorted(allowed(w["b_counts"])) if k*sign>0]
            support[name].append(len(ks))
            for k,(ctr,width) in {"endpoint":(ec,er),"retained_position":(rc,rad)}.items():
                for tag,r in [("native_radius",width),("common_width",rad)]:
                    v=score(at_radius(ctr,r),t,2*r)
                    cells[k,tag,name].append((v,v))
            for k,arr in raw.items():
                pad=reg[k][1]
                for tag in ("raw","frozen_pad","common_width"):
                    def pred(offset):
                        l,m,u=arr[str(offset)]
                        if tag=="frozen_pad": return (l-pad,m,u+pad)
                        if tag=="common_width": return at_radius(m,rad)
                        return (l,m,u)
                    width=2*rad if tag=="common_width" else None
                    a=score(pred(0),t,width)
                    b=avg([score(pred(k),t,width) for k in ks])
                    cells[k,tag,name].append((a,b))
    return dict(kind=d["kind"],walk_id=d["walk_id"],windows=len(y),locked_sha256=expected,
      common_width_m=2*rad,offsets_per_window=dict(support),
      summaries=[dict(fit=k,variant=v,direction=s,n_windows=len(rows),
                      sync=fmt(avg([a for a,b in rows])),shifted=fmt(avg([b for a,b in rows])),
                      delta=fmt(avg([tuple(x-y for x,y in zip(a,b)) for a,b in rows])))
                 for (k,v,s),rows in sorted(cells.items())])

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("freeze","score"))
    p.add_argument("forecast",type=Path)
    p.add_argument("lock",type=Path)
    p.add_argument("--lock-sha");p.add_argument("--target",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.phase=="freeze":
        assert a.target is None and a.out is None and a.lock_sha is None
        write(a.lock,freeze(a.forecast)); print("forecast_lock_sha256",sha(a.lock))
    else:
        assert a.target and a.out and a.lock_sha
        result=summarize(a.forecast,a.lock,a.lock_sha,a.target)
        write(a.out,result); print(result["kind"],result["windows"],len(result["summaries"]))
if __name__=="__main__": main()
