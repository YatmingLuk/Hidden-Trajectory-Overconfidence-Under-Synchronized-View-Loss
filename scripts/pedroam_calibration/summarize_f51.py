"""Verify invariants and summarize F51 per walk, receipt and scale from grouped rows."""
import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path
from statistics import mean

SCALES=("s1","s1_p04","three_block")
METRICS=("coverage_fraction","width_m","predictive_median_mae_m","interval_score_m")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("grouped",type=Path)
    a=p.parse_args()
    with a.grouped.open() as f:
        rows=list(csv.DictReader(f))
    groups=defaultdict(list)
    ids=set()
    for r in rows:
        key=tuple(r[k] for k in ("panel","recipe","architecture","seed","sign","arm"))
        assert key not in ids
        ids.add(key)
        assert len(set(r[f"{k}_predictive_median_mae_m"] for k in SCALES))==1
        groups[r["panel"],r["recipe"],r["arm"]].append(r)
    output={}
    for (panel,recipe,arm),r in groups.items():
        assert len(r)==12 and len({x["paired_windows"] for x in r})==1
        out=output.setdefault(panel,{}).setdefault(recipe,{})
        out[arm]={k:{m:mean(float(x[f"{k}_{m}"]) for x in r) for m in METRICS} for k in SCALES}
    print(json.dumps(output,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
