"""Source-only attribution of the fixed empirical padding threshold."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import torch

from pmsd.decision_kernel import nonconf, quantile, calibration
from scripts.pmsd_native_sequence_pilot import (ARCHIVE,README,EXPECTED,SEEDS,
    batch_predict,model_fit,setup,sha,take_uliss,training,windows)
from scripts.pmsd_tampere_reference_reveal import read
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

def tail(groups):
    points=[]
    for passid,rows in groups.items():
        for z,y in rows:
            for side in (-1,1):
                k=[i for i in z if i*side>0]
                if k:
                    points.append((nonconf(z[0],y),F(1,2),passid,"sync"))
                    points.extend((nonconf(z[i],y),F(1,2*len(k)),passid,
                                   "earlier" if side<0 else "later") for i in k)
    def q(rs):
        return quantile(((x,w) for x,w,*_ in rs),F(9,10))
    h=q(points)
    pairs=[(y,z[0],{k:v for k,v in z.items() if k}) for rows in groups.values() for z,y in rows]
    assert h==calibration(pairs)["adjustment"]
    each={}
    for pid in groups:
        rr=[(x,w) for x,w,p,_ in points if p==pid]
        each[pid]={"windows":len(groups[pid]),"weight":float(sum(w for x,w in rr)),
                   "weight_strictly_above_cutoff":float(sum(w for x,w in rr if x>h)),
                   "weight_exactly_at_cutoff":float(sum(w for x,w in rr if x==h)),
                   "pass_only_pad_m":q(rr)}
    return {"joint_pad_m":h,"weight_by_pass":each,
            "cutoff_sources":[[p,a] for x,w,p,a in points if x==h]}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","uliss","archive","readme"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README
    e={}
    assert preflight(a.vienna,e)==read("results/pmsd_three_arm_fit.json")["source"]
    support=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    src={n:windows(setup(a.vienna,n),support["vienna_r16"]["archived_support"][n]) for n in EXPECTED}
    cal=take_uliss(a.uliss,(2,3),support,"S1")
    orig=read("results/pmsd_tampere_sequence_replay.json")["results"]
    new=read("results/pmsd_three_arm_fit.json")["results"]
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={"continuous_only":training(src),"three_arm":fit_inputs(src,e)}
    result={}
    for seed in SEEDS:
        result[seed]={}
        for arch in ("transformer","bigru"):
            result[seed][arch]={}
            for k,fit in plans.items():
                m=model_fit(arch,"full",seed,*fit)
                if k=="continuous_only":
                    exp=orig[str(seed)][arch]["full"]
                    h,key=exp["unchanged_ULISS_S1_pad_m"],exp["regenerated_state_sha256"]
                else:
                    exp=new[str(seed)][arch]
                    h,key=exp["new_S1_pad_m"],exp["new_state_sha256"]
                assert state_digest(m)==key
                d=tail({p:batch_predict(m,rs,"full") for p,rs in cal.items()})
                assert d["joint_pad_m"]==h
                result[seed][arch][k]=d
    print(json.dumps({"scope":"S1 calibration scores only; no held-out predictions, tuning, or padding changes",
                      "results":result},indent=2,allow_nan=False))
if __name__=="__main__":
    main()
