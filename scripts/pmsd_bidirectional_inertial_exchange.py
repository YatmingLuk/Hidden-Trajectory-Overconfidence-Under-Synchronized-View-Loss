"""F17: separate the feature values newly exposed and removed by a B mask shift."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from scripts.pmsd_exchanged_inertial_signal import (
    DEVICES, aggregate, intervene, per_arm, read, recently_visible, sha,
    verify_inputs, verify_native,
)
from scripts.pmsd_real_neural_pilot import dump, predict, take_uliss
from scripts.pmsd_tampere_shared_support import S3, S4, audit
from scripts.uliss_external_score import ARCHIVE, README


def sync_edit(x0, xk, value):
    dest=x0.copy()
    withdrawn=recently_visible(xk,x0)
    if not withdrawn.any():
        raise ValueError("no removed B cells")
    dest[withdrawn,1]=value
    np.testing.assert_array_equal(dest[:,[0,2,3]],x0[:,[0,2,3]])
    np.testing.assert_array_equal(dest[~withdrawn],x0[~withdrawn])
    assert np.all(dest[:,1][dest[:,3]==0]==0)
    return dest


def cell(batch,params,pad,old):
    # Under a fixed score contrast the two endpoint-score changes add
    # exactly. Use all four branches to check and expose that identity.
    variants=("native","restored_neutral","removed_neutral","both_neutral")
    measures={v:{mode:defaultdict(list) for mode in ("raw","adjusted")} for v in variants}
    n=0
    for i,((x,y),(native,_)) in enumerate(zip(batch,predict(batch,"full",params))):
        magnitudes=sorted(k for k in x if k>0)
        for k in magnitudes:
            z=intervene(x,k)
            if z is None:
                continue
            n+=1
            value,restored=z
            for sign in (-k,k):
                tag="earlier" if sign<0 else "later"
                ysync=sync_edit(x[0],x[sign],value)
                yshift=restored[sign][0]
                q,_=predict([({0:ysync,sign:yshift},y)],"full",params)[0]
                combos=((native[0],native[sign]),(native[0],q[sign]),
                        (q[0],native[sign]),(q[0],q[sign]))
                for mode,a in (("raw",0),("adjusted",pad)):
                    s=[per_arm(p,r,y,a) for p,r in combos]
                    np.testing.assert_allclose(s[3]-s[0],s[1]-s[0]+s[2]-s[0],rtol=0,atol=1e-12)
                    for name,v in zip(variants,s):
                        measures[name][mode][(i,tag)].append(v)
    if n!=old["magnitudes_retained"]:
        raise ValueError("F16 denominator differs")
    result={"retained_magnitudes":n,"sides":{}}
    for side in ("earlier","later"):
        for mode in ("raw","adjusted"):
            q={name:aggregate({i:v for (i,t),v in measures[name][mode].items() if t==side})
               for name in variants}
            for name,prev in (("native","native"),("restored_neutral","intervened")):
                np.testing.assert_allclose(q[name],old["sides"][side][prev+"_"+mode],rtol=0,atol=1e-10)
            result["sides"].setdefault(side,{})[mode]=q
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("tampere","frozen","uliss","uliss-archive","uliss-readme","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    f09,s11=verify_inputs(a)
    f12=read("results/pmsd_tampere_frozen_neural.json")
    f16=read("results/pmsd_exchanged_inertial_signal.json")
    params=read(a.frozen/"weights.json")["full"]["parameters"]
    pad=read(a.frozen/"calibration.json")["full"]["adjustment"]
    z={"scope":"Conditional fixed-model input intervention, no field validation",
       "score_columns":f16["paired_score_columns"],"walks":{}}
    for walk in (S3,S4):
        data={}
        if audit(a.tampere,walk,collect_fixed=data)!=s11["walks"][walk]:
            raise ValueError("frozen paired support changed")
        z["walks"][walk]={}
        for d in DEVICES:
            batch=data[d]
            verify_native(batch,params,pad,f12["results"][walk]["full"][d])
            z["walks"][walk][d]=cell(batch,params,pad,f16["walks"][walk][d])
    if sha(a.uliss_archive)!=ARCHIVE or sha(a.uliss_readme)!=README:
        raise ValueError("ULISS source SHA mismatch")
    support=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    batch=sum(take_uliss(a.uliss,(6,4,5),support,"S2").values(),[])
    verify_native(batch,params,pad,f09["results"]["full"]["all"])
    z["ULISS_S2"]=cell(batch,params,pad,f16["ULISS_S2"])
    dump(a.out,z)


if __name__=="__main__":
    main()
