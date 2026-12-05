"""Recompute the F73 three-reference update, keeping the exact predictions."""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from scripts.pedroam_calibration.pmsd_f71_reference_fusion import hull, intersect, area, limit
from scripts.pedroam_calibration.pmsd_f70_optical_score import summarize


def replay(f, old):
    ps=f["reference_polygons_chord_m"]
    p={c:[np.asarray(x) for x in q] for c,q in ps.items()}
    arms={k:tuple(v[z] for z in ("lower_m","median_m","upper_m")) for k,v in old["arms"].items()}
    arms["ep"]=tuple(old["endpoint_only_median_m"]+q for q in (-.4,0,.4))
    out={}
    for d in (0,.25):
        q={c:hull(x+delta for x in v for delta in itertools.product((-d,d),repeat=2)) for c,v in p.items()}
        baseline=intersect(q["C4"],q["C6"])
        with_c2=intersect(baseline,q["C2"])
        old_key="reference_fusion_nominal" if not d else "reference_fusion_plus_0p25m"
        assert np.allclose(limit(baseline,0),old["reference_quality"][old_key]["joint_chord_m"],atol=1e-10)
        out[str(d)]={}
        for label,z in (("baseline",baseline),("plus_C2",with_c2)):
            support=limit(z,0)
            scores={} if support is None else {k:summarize(arms[j],arms[h],*support) for k,(j,h) in
                {"sync_minus_earlier":("0","-1"),"sync_minus_later":("0","1"),
                 "earlier_minus_endpoint":("-1","ep"),"later_minus_endpoint":("1","ep")}.items()}
            out[str(d)][label]=dict(area_m2=area(z),target_range_m=support,contrasts=scores)
    return dict(screen=f["screen"],domains=out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("fixture","f73","output"):
        p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(replay(json.loads(a.fixture.read_text()),json.loads(a.f73.read_text())),indent=2,allow_nan=False)+"\n")
