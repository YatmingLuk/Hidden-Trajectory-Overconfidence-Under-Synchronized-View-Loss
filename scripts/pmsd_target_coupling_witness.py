"""F18: same observable law and budgets; different hidden-target coupling."""
import argparse
import json
from math import sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np

from pmsd.design import Grid, block, budget, offsets
from pmsd.gaussian_oracle import statistics


def run(samples=200_000, seed=173018):
    g=Grid(0,24,1)
    w=block(g,10)
    b={j:[()] for j in g.domain}
    legal=offsets(g,w,b)
    k=2
    masks={0:set(w),-k:set(legal[-k][0]),k:set(legal[k][0])}
    # The pair with the later B gap restores the left end of the sync gap
    # and drops formerly visible cells on the right. Mirror for earlier.
    gain={s:masks[0]-masks[s] for s in (-k,k)}
    loss={s:masks[s]-masks[0] for s in (-k,k)}
    assert all(len(v)==k for v in [*gain.values(),*loss.values()])
    assert len(set.union(*gain.values(),*loss.values()))==4*k
    for v in masks.values():
        assert budget(b,v)==(10,10) and g.q in v
    keep={s:np.array([j not in v for j in g.domain]) for s,v in masks.items()}
    # Identical observable (A,B) draws in all worlds. Shared A coefficient
    # gives identical marginal (A,Y) laws; Y differs across worlds but is
    # shared across all masks within each world.
    rng=np.random.default_rng(seed)
    a=rng.normal(size=samples)
    v=rng.normal(size=(samples,len(g.domain)))
    e=rng.normal(size=samples)
    norm=NormalDist()
    z=norm.inv_cdf(.95)
    worlds={}
    for tag, locations in (("later_restores_signal",gain[k]),
                           ("earlier_restores_signal",gain[-k]),
                           ("both_shifts_remove_signal",loss[k]|loss[-k])):
        c=np.array([.6/sqrt(len(locations)) if j in locations else 0. for j in g.domain])
        assert np.isclose(c@c,.36,rtol=0,atol=1e-14)
        y=.4*a+v@c+.8*e
        arms={}
        # The fixed-width witness uses the known A-only residual variance;
        # this is neither fitted calibration nor a frozen learned model.
        for s, ok in keep.items():
            m=.4*a+v[:,ok]@c[ok]
            sd=sqrt(1-c[ok]@c[ok])
            absolute=np.abs(y-m)
            fixed=statistics(sd,z)
            oracle=statistics(sd,z*sd)
            empirical=np.array([(absolute<=z).mean(),(absolute<=z*sd).mean(),absolute.mean()])
            expected=np.array([fixed[0],oracle[0],oracle[2]])
            if samples >= 100_000 and np.max(np.abs(empirical-expected))>.01:
                raise ValueError("simulation failed analytic check")
            arms[s]={"variance":sd**2,"fixed_width":fixed.tolist(),
                     "matched_oracle":oracle.tolist(),"empirical_fixed_coverage_oracle_coverage_mae":empirical.tolist()}
        contrasts={s:{metric:(np.array(arms[0][metric])-arms[s][metric]).tolist()
                      for metric in ("fixed_width","matched_oracle")} for s in (-k,k)}
        worlds[tag]={"coupled_cells":sorted(locations),"arms":arms,"sync_minus_shift":contrasts}
    # Without labels the three worlds have not just equal marginal row
    # distributions but the identical visible draws in this simulation.
    return {"scope":"Analytic/simulated mechanism witness, no field inference",
            "seed":seed,"samples":samples,"score_order":["coverage","width","mae","interval_score"],
            "target_cell":g.q,"masks":{s:sorted(v) for s,v in masks.items()},
            "B_deleted_raw_rows_and_cells":[10,10],"worlds":worlds}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n")
