"""Explain coverage saturation in F09, without re-fitting or choosing a pad."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.decision_kernel import nonconf
from scripts.pmsd_real_neural_pilot import VARIANTS, predict, take_uliss
from scripts.uliss_external_score import ARCHIVE, README


def curve(pred, pad):
    sync=np.array([nonconf(p[0],y) for p,y in pred])
    shifts={name:[np.array([nonconf(v,y) for k,v in p.items() if k*s>0])
                  for p,y in pred] for name,s in (("earlier",-1),("later",1))}
    events=np.unique([0.,pad,*sync,*[v for group in shifts.values() for row in group for v in row]])
    sizes={name: np.array([len(r) for r in group]) for name,group in shifts.items()}
    def at(x):
        a=float(np.mean(sync<=x))
        return {"sync":a,**{name:float(np.mean([np.count_nonzero(row<=x)/n
                    for row,n in zip(group,sizes[name])])) for name,group in shifts.items()}}
    cap=max(sync.max(),*(max(row.max() for row in group) for group in shifts.values()))
    differences={name:np.array([at(x)["sync"]-at(x)[name] for x in events]) for name in shifts}
    return dict(n=len(pred),first_pad_all_arms_covered_m=float(cap),
                coverage_at_landmarks={tag:at(x) for tag,x in (
                     ("raw",0.),("half_s1_pad",pad/2),("first_all_covered",cap),("s1_pad",pad))},
                interval_after_first_all_covered_to_s1_pad_m=float(pad-cap),
                signed_difference_over_breakpoints={name:dict(min=float(v.min()),max=float(v.max()),
                    first_permanent_zero_pad_m=float(events[np.flatnonzero(np.abs(v)>1e-12)[-1]+1])
                    if np.any(np.abs(v)>1e-12) else 0.) for name,v in differences.items()})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("uliss","archive","readme","frozen","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    for path,h in ((a.archive,ARCHIVE),(a.readme,README)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=h: raise ValueError("source digest")
    original=json.loads(Path("results/pmsd_real_neural_pilot.json").read_text())
    def frozen_art(name,key):
        path=a.frozen/name
        if hashlib.sha256(path.read_bytes()).hexdigest()!=original[key]:
            raise ValueError("F09 artifact hash mismatch")
        return json.loads(path.read_text())
    weights=frozen_art("weights.json","frozen_weight_sha256")
    pads=frozen_art("calibration.json","calibration_sha256")
    support=json.loads(Path("results/pmsd_mirrored_real_scores.json").read_text())["symmetric_offsets_only"]["cohorts"]
    test=take_uliss(a.uliss,(6,4,5),support,"S2")
    groups={"all":sum(test.values(),[]),"static":test["TEST_06"],"moving":test["TEST_04"]+test["TEST_05"]}
    out={}
    for v in VARIANTS:
        pad=pads[v]["adjustment"]
        out[v]=dict(s1_pad_m=pad,groups={})
        for g,rows in groups.items():
            pred=predict(rows,v,weights[v]["parameters"])
            q=curve(pred,pad)
            for label,st in (("raw","raw"),("s1_pad","adjusted")):
                measured=q["coverage_at_landmarks"][label]
                for sign in ("earlier","later"):
                    archived=original["results"][v][g][st][sign]
                    np.testing.assert_allclose([measured["sync"],measured[sign]],
                                               [archived["sync"][0],archived["shifted"][0]],atol=1e-12)
            out[v]["groups"][g]=q
    a.out.write_text(json.dumps(dict(scope="Diagnostic only; no test-set pad selected",
           weights_sha256=original["frozen_weight_sha256"],results=out),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()

