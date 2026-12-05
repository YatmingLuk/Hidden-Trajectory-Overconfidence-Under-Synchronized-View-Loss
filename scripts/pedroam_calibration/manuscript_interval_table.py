"""Re-tabulate existing F105 arm-score summaries; no raw data, labels or inference."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

INPUT = "ea634533dc2bd30771ef21fbac26b5fc60988963168274dc79ca3f29b2bdfcf5"
METRIC = ["coverage","width_m","mae_m","interval_score_m"]
TIES = ("original_tie","alternative_tie")
PADS = ("raw","s1_p04")
SIDES = ("earlier","later")
PANELS = ("p03","pixel7","samsung_a52","oneplus_nord2","TEST_04","TEST_05","TEST_06")

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def means(rs):
    return [mean(v) for v in zip(*rs)]

def equal(a,b):
    return all(math.isclose(x,y,abs_tol=1e-12,rel_tol=1e-12) for x,y in zip(a,b))

def build(f105, intermediates):
    assert digest(f105)==INPUT
    d=json.loads(f105.read_bytes())
    assert d["metrics"]==METRIC and d["window_count_min_max"]==[1,7]
    assert [digest(p) for p in intermediates]==d["f104_inputs_sha256"]
    expected={tuple(x["cell"]):x for x in d["cells"]}
    fit={}
    for p in intermediates:
        for panel,seed,model,recipe,k,tie,pad,n,arm in json.loads(p.read_bytes())["fit_rows"]:
            if tie not in TIES:
                continue
            key=(tie,pad,panel,seed,model,recipe,k)
            assert key not in fit
            assert n in range(1,8) and len(arm)==3 and all(len(xs)==4 for xs in arm)
            fit[key]=(n,arm)
    assert len(fit)==1344
    cells=defaultdict(list)
    denominators=defaultdict(dict)
    for (tie,pad,panel,seed,model,recipe,k),(n,arm) in sorted(fit.items()):
        n0,raw=fit[(tie,"raw",panel,seed,model,recipe,k)]
        assert n==n0 and all(x[2]==y[2] for x,y in zip(arm,raw))
        count=denominators[panel].setdefault(k,n)
        assert n==count
        for i,side in enumerate(SIDES,start=1):
            record=(arm[0],arm[i])
            for key in [(tie,pad,side,panel),(tie,pad,side),(tie,pad,"all"),
                        (tie,pad,"walk",panel),(tie,pad,side,model,recipe)]:
                cells[key].append(record)
    assert set(expected)=={k for k in cells if not (len(k)==4 and k[2] in SIDES)}
    def stats(rows):
        a=means(x for x,y in rows); b=means(y for x,y in rows)
        v=means([x-y for x,y in zip(as_,bs)] for as_,bs in rows)
        joint=sum(x[0]<y[0] and x[2]>y[2] and x[1]*y[2]-y[1]*x[2]<0 for x,y in rows)
        lo=sum(x[0]<y[0] for x,y in rows)
        hi=sum(x[0]>y[0] for x,y in rows)
        return a,b,v,joint,lo,hi
    for key,ref in expected.items():
        rows=cells[key]; a,b,v,joint,lo,hi=stats(rows)
        assert len(rows)==ref["n"]
        assert equal(a,ref["sync_means"]) and equal(b,ref["offset_means"])
        assert equal(v,ref["paired_delta_and_P_means"][:4])
        assert [joint,lo,hi]==[ref["counts"][x] for x in ("joint","coverage_lower_sync","coverage_higher_sync")]
    out=[]
    for t in TIES:
        for sign in SIDES:
            for pa in PADS:
                for panel in ("all",*PANELS):
                    key=(t,pa,sign) if panel=="all" else (t,pa,sign,panel)
                    rows=cells[key]; a,b,v,joint,lo,hi=stats(rows)
                    assert len(rows)==(336 if panel=="all" else 48)
                    rec=dict(tie=t,shift=sign,calibration=pa,panel=panel,
                        n_fit_magnitude_pairs=len(rows),joint_sign_pairs=joint,
                        lower_sync_coverage_pairs=lo,higher_sync_coverage_pairs=hi,
                        n_windows_by_magnitude_1_2_3_4_s=";".join(str(denominators[panel][k]) for k in range(1,5)) if panel!="all" else "")
                    for label, values in [("sync",a),("shifted",b),("sync_minus_shifted",v)]:
                        for metric,value in zip(METRIC,values):
                            rec[f"{label}_{metric}"]=value
                    out.append(rec)
    assert len(out)==64
    return out,denominators

def main():
    q=argparse.ArgumentParser(description=__doc__)
    for name in ("f105","phone","uliss","csv"):
        q.add_argument(name,type=Path)
    s=q.parse_args()
    rows,counts=build(s.f105,(s.phone,s.uliss))
    with s.csv.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("rows:",len(rows),"sha256:",digest(s.csv))
    for r in rows:
        if r["panel"]=="all":
            cols=[(r[f"sync_{m}"],r[f"shifted_{m}"]) for m in METRIC]
            print(r["tie"],r["shift"],r["calibration"], r["joint_sign_pairs"],cols)
    print("panel support by absolute magnitude:",dict(counts))

if __name__=="__main__":
    main()
