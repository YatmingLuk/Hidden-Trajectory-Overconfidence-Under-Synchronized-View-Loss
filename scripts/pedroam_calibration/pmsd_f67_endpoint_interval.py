"""IdeaSpark S6 interpolation residual intervals on F49 and F48 holdouts."""
import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
from statistics import mean

import numpy as np

from pmsd.decision_kernel import interval_quantiles
from pmsd.design import paired_score
from scripts.pedroam_calibration.pmsd_f47_calibration_only import data_windows
from scripts.pedroam_calibration.pmsd_f61_point_endpoint import (
    ARCHIVE, BASE, P03_SHA, R, README, RECIPES, read, sha, take_uliss,
)

P04_SHA = "cc295689f6c26f2a33871835bfe0f6d14a578ad27feb9a76890569b3ad10dd48"
METRICS=("coverage","width_m","median_mae_m","interval_score_m")
SOURCES=("F61_point_endpoint.json","F48_grouped_holdout_scores.csv",
         "F49_P03_grouped_scores.csv","F49_P03_support.json","F49_P03_clock.json",
         "F50_timebase_aggregate.json")


def fit(*blocks):
    # The archived target y is already in the endpoint-detrended frame:
    # y = independently projected midpoint minus half the observed chord.
    # Every eligible 24 s calibration window contributes exactly once.
    w = [(y,Fraction(1,len(blocks)*len(rows))) for rows in blocks for _,y in rows]
    assert sum(v for _,v in w)==1
    return interval_quantiles(w,.1)


def ctrl(rows,bounds):
    v = []
    for xs,y in rows:
        # Independent of masks; passing all eligible arm keys checks that
        # the comparison covers exactly the paired holdout support.
        assert 0 in xs and any(k<0 for k in xs) and any(k>0 for k in xs)
        a = {k:paired_score(bounds,y) for k in xs}
        assert all(q==a[0] for q in a.values())
        v.append(a[0])
    return dict(zip(METRICS,map(float,np.asarray(v).mean(axis=0))))


def neural(panel,n,arm,pad,recipe):
    p = R/("F49_P03_grouped_scores.csv" if panel=="P03" else "F48_grouped_holdout_scores.csv")
    with p.open() as f:
        rr = [x for x in csv.DictReader(f) if x["arm"]==arm and x["recipe"]==recipe
              and (panel=="P03" or x["panel"]==panel)]
    assert len(rr)==12 and len({(r["seed"],r["architecture"],r["sign"]) for r in rr})==12
    assert {int(r["windows" if panel=="P03" else "test_windows"]) for r in rr}=={n}
    f = METRICS if panel=="P03" else ("coverage_fraction","width_m","predictive_median_mae_m","interval_score_m")
    return dict(zip(METRICS,(mean(float(x[pad+"_"+k]) for x in rr) for k in f)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("p03","p04","s1","s2","archive","readme","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README
    assert sha(a.p03)==P03_SHA and sha(a.p04)==P04_SHA
    info=read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    s1=take_uliss(a.s1,(2,3),info,"S1")
    assert {k:len(x) for k,x in s1.items()}=={"TEST_02":2,"TEST_03":7}
    s=list(s1["TEST_02"])+list(s1["TEST_03"])
    rw = read(BASE/"results/pmsd_pedroam_calibration_support.json")["P04"]["members"]
    r = data_windows(a.p04,"P04",rw,12)
    bounds={"s1":fit(s),"s1_p04":fit(s,r)}
    # All calibration cutoffs are determined without reading holdout targets.
    p03_clock=read(R/"F49_P03_clock.json")
    assert p03_clock["unfiltered_cross_app_time_differences"]["absolute_ms_p95_max"][-1]<=2
    p03=data_windows(a.p03,"P03",read(R/"F49_P03_support.json")["members"],31)
    u=take_uliss(a.s2,(4,5,6),info,"S2")
    assert {k:len(x) for k,x in u.items()}=={"TEST_04":7,"TEST_05":7,"TEST_06":12}
    tests={"P03":p03,"ULISS_S2":sum(u.values(),[])}
    old=read(R/"F61_point_endpoint.json")["panels"]
    by={}
    for panel,rows in tests.items():
        assert abs(mean(abs(y) for _,y in rows)-old[panel]["endpoint_mae_m"])<1e-10
        rr={}
        for pad,b in bounds.items():
            c=ctrl(rows,b)
            arms={arm:{rec:neural(panel,len(rows),arm,pad,rec) for rec in RECIPES}
                  for arm in ("sync","shifted")}
            rr[pad]=dict(endpoint=c,neural=arms)
        by[panel]=dict(windows=len(rows),point_interpolation_mae_m=old[panel]["endpoint_mae_m"],probabilistic=rr)
    out=dict(method="Exact empirical residual quantiles .05/.50/.95, S1 only or equal S1/P04 acquisition-block mixture. No holdout calibration or neural inference.",
             scope="Descriptive same-support ordinary-walk assessment; windows are not independent participants. Shift directions averaged separately in existing source tables, then equally for this summary.",
             source_sha256={**{n:sha(R/n) for n in SOURCES},
                            **{n:sha(BASE/"results"/n) for n in ("pmsd_pedroam_calibration_support.json","pmsd_mirrored_real_scores.json")},
                            "pedroam_P03_zip":P03_SHA,
                            "pedroam_P04_zip":P04_SHA,"uliss_archive":ARCHIVE,"uliss_readme":README},
             calibration_windows={"S1":9,"P04":12}, panels=by)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
