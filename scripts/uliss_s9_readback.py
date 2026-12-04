"""Descriptive S9 signs on fixed published ULISS equal-person aggregates."""
import argparse
import json
from pathlib import Path

from pmsd.day_inference import METRICS,values


def readback(source):
    if source["metric_order"][:3]!=["coverage","width_m","absolute_error_m"]:
        raise ValueError("unexpected metric order")
    panel=source["equal_person"]
    out=[]
    for side in ("left","right"):
        for t in (-1,0,1):
            suffix=f"{side}/label_shift_{t:+}s"
            s,o=(panel[f"{a}/{suffix}"] for a in ("sync","offset"))
            if s["people"]!=o["people"] or s["people"]!=2:
                raise ValueError("expected pinned equal-person summaries")
            v=dict(zip(METRICS,map(float,values([*s["mean"][:3],*o["mean"][:3]],.9))))
            out.append(dict(side=side,reference_label_shift_s=t,people=2,delta_coverage_pp=100*v["delta_c"],
                            delta_abs_error_m=v["delta_e"],delta_width_m=v["delta_w"],cross_product_m2=v["cross_product"],
                            raw_predicted_directions=(v["delta_c"]<0<v["delta_e"] and v["cross_product"]<0)))
    return {"scope":"descriptive non-neural outside strict metro; no intervals, no falsification or joint evidence",
            "rows":out}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    a=p.parse_args()
    print(json.dumps(readback(json.loads(a.input.read_text())),indent=2,sort_keys=True))
