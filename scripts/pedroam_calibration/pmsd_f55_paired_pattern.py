"""F55: descriptive S7/S9 signed contrasts across frozen pads on real-walk panels."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean

from pmsd_f54_coverage_bracket import BASE, REL, SOURCES, check

TOL=1e-9
NOMINAL=.9
PADS=("s1","s1_p04","three_block")

def direction(x):
    return -1 if x < -TOL else 1 if x > TOL else 0

def contrast(s,o):
    c,w,e,p=s
    co,wo,eo,po=o
    assert wo>0 and eo>0
    return (c-co,w-wo,e-eo,w*eo-wo*e,p-po)

def markers(v):
    c,w,e,g,_=map(direction,v)
    return dict(coverage_lower=c==-1,coverage_equal=c==0,coverage_higher=c==1,
                median_error_higher=e==1,width_growth_lags_error=g==-1,
                joint_direction_only=(c==-1 and e==1 and g==-1))

def load():
    result={}
    refs=check(BASE)["source_sha256"]
    for round_,(name,ncol,cov,_) in SOURCES.items():
        fd=BASE/REL/name
        assert hashlib.sha256(fd.read_bytes()).hexdigest()==refs[name]
        fields=("coverage" if cov=="_coverage" else "coverage_fraction","width_m",
                "median_mae_m" if round_=="F49" else "predictive_median_mae_m","interval_score_m")
        with fd.open(newline="") as fp:
            for r in csv.DictReader(fp):
                if r["arm"] not in ("sync","shifted"):
                    continue
                key=tuple([round_,r.get("panel","PedROAM_P03")]+[r[k] for k in ("recipe","seed","architecture","sign")])
                dst=result.setdefault(key,{})
                assert r["arm"] not in dst
                dst[r["arm"]]=(int(r[ncol]),{p:tuple(float(r[p+"_"+f]) for f in fields)
                              for p in (PADS[:2] if round_=="F49" else PADS)})
    assert len(result)==216 and all(set(z)=={"sync","shifted"} for z in result.values())
    return result

def work():
    pairs=load()
    groups=defaultdict(list)
    all_flags=defaultdict(Counter)
    comparisons=defaultdict(Counter)
    exceptions=[]
    pad_shift_error_max=0.
    for (round_,panel,recipe,seed,arch,sign),v in pairs.items():
        ns,ss=v["sync"]; no,oo=v["shifted"]
        assert ns==no and set(ss)==set(oo)
        ref=contrast(ss["s1"],oo["s1"])
        for pad,s in ss.items():
            o=oo[pad]; d=contrast(s,o); flags=markers(d)
            all_flags[pad].update(k for k,b in flags.items() if b)
            all_flags[pad].update({"pairs":1,"sync_below_nominal":int(s[0]<NOMINAL-TOL),
                                   "shifted_below_nominal":int(o[0]<NOMINAL-TOL)})
            groups[round_,panel,recipe,sign,pad].append((ns,s,o,d,flags))
            if pad=="s1":
                continue
            ds=s[1]-ss["s1"][1]; do=o[1]-oo["s1"][1]
            assert abs(ds-do)<TOL and abs(d[1]-ref[1])<TOL
            assert abs(s[2]-ss["s1"][2])<TOL and abs(o[2]-oo["s1"][2])<TOL and abs(d[2]-ref[2])<TOL
            err=abs(d[3]-(ref[3]-ds*ref[2]))
            pad_shift_error_max=max(pad_shift_error_max,err)
            assert err<TOL
            if abs(d[0]-ref[0])>TOL:
                exceptions.append(dict(source=round_,panel=panel,recipe=recipe,seed=seed,architecture=arch,
                    sign=sign,pad=pad,windows=ns,sync_coverage=s[0],shifted_coverage=o[0],coverage_delta=d[0],
                    median_mae_delta_m=d[2],relative_width_cross_product_m2=d[3],joint_direction_only=flags["joint_direction_only"]))
            stats=comparisons[pad]
            stats.update({"pairs":1,"coverage_gap_value_changes":int(abs(d[0]-ref[0])>TOL),
                "coverage_gap_sign_changes":int(direction(d[0])!=direction(ref[0])),
                "relative_width_sign_changes":int(direction(d[3])!=direction(ref[3])),
                "joint_direction_changes":int(flags["joint_direction_only"]!=markers(ref)["joint_direction_only"])})
    out=[]
    for (round_,panel,recipe,sign,pad),vv in sorted(groups.items()):
        assert len(vv)==6 and len({r[0] for r in vv})==1
        s=tuple(mean(z[1][i] for z in vv) for i in range(4))
        o=tuple(mean(z[2][i] for z in vv) for i in range(4))
        # Recompute S9 cross-product on the displayed weighted means; not an average of products.
        d=contrast(s,o)
        out.append(dict(source=round_,panel=panel,recipe=recipe,sign=sign,pad=pad,windows=vv[0][0],
            fit_pairs=len(vv),sync_coverage=s[0],shifted_coverage=o[0],
            sync_nominal_gap=s[0]-NOMINAL,shifted_nominal_gap=o[0]-NOMINAL,
            sync_width_m=s[1],shifted_width_m=o[1],sync_median_mae_m=s[2],shifted_median_mae_m=o[2],
            coverage_delta=d[0],width_delta_m=d[1],median_mae_delta_m=d[2],
            relative_width_cross_product_m2=d[3],interval_score_delta_m=d[4],
            joint_direction_fits=sum(z[4]["joint_direction_only"] for z in vv),
            **markers(d)))
    assert len(out)==104 and [all_flags[x]["pairs"] for x in PADS]==[216,216,192]
    return dict(nominal_coverage=NOMINAL,
                matched_pairs_by_pad=all_flags,changes_from_s1=comparisons,
                max_cross_product_identity_residual_m2=pad_shift_error_max,
                nonzero_coverage_change_fit_pairs=exceptions,paired_aggregate_rows=out)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    # Identical widths plus worse synchronized median error gives a negative product.
    assert contrast((.8,10.,3.,12.),(.9,10.,2.,10.))[3]==-10.
    a.out.write_text(json.dumps(work(),indent=2,sort_keys=True,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
