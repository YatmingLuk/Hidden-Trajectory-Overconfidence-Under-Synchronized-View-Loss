"""Audit F23's proposed native allocation comparison before scoring."""
import json
import math
from pathlib import Path

def build(root=Path("results")):
    read=lambda name: json.loads((root/(name+".json")).read_text())
    support=read("pmsd_mirrored_real_scores")["symmetric_offsets_only"]["cohorts"]
    a=support["uliss_r18"]["archived_support"]
    b=support["uliss_r17"]["archived_support"]
    fit_adapt={k:a[k]["scored"] for k in ("TEST_02","TEST_03")}
    test={k:(b if k=="TEST_06" else a)[k]["scored"] for k in ("TEST_04","TEST_05","TEST_06")}
    n=sum(fit_adapt.values())
    def attainable(m):
        return math.ceil(.9*(m+1))<=m
    assert n==read("pmsd_real_neural_pilot")["calibration"]["full"]["supported_trips"]
    counts={q:{"fit":int(n*q),"calibrate":n-int(n*q),"finite_rank":attainable(n-int(n*q))}
            for q in (0,.25,.5,.75)}
    t=read("pmsd_tampere_shared_support")
    return {"scope":"Archived symmetric-offset support; no rescoring, no formal inference",
            "vienna_source_windows":{k:v["scored"] for k,v in support["vienna_r16"]["archived_support"].items()},
            "uliss_S1_adaptation_windows":fit_adapt,"uliss_S2_held_out_windows":test,
            "optimistic_window_rank_only":counts,
            "independence_warning":"S1 is one participant; offsets and windows cannot be counted as independently exchangeable groups.",
            "tampere_windows_by_walk":{k:v["windows"].get("both_rover_brackets_fix",0) for k,v in t["walks"].items()},
            "tampere_independence_warning":"Two co-carried phones per physical walk; both walks recorded on one date."}
if __name__=="__main__":
    print(json.dumps(build(),indent=2))
