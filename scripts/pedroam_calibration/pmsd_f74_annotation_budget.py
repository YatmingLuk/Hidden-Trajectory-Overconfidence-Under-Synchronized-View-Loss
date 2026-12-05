"""One ideal independent label: exact contraction of optical contrast bounds.

No new labels are generated. The product set is an outer envelope at fixed
inputs, not a probabilistic independence or population sampling assumption.
"""
import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path

from scripts.pedroam_calibration.pmsd_f70_optical_score import summarize
from pmsd.design import paired_score

SCHEMES = {
    "nominal": ("0.0", "C6_only_nominal", "reference_fusion_nominal"),
    "spatial_stress": ("0.25", "C6_only_plus_0p25m", "reference_fusion_plus_0p25m"),
}
EPISODES = ("F70_F71", "F72", "F73")
PAIRS = {"sync_minus_earlier": ("0", "-1"), "sync_minus_later": ("0", "1"),
         "earlier_minus_endpoint": ("-1", "ep"), "later_minus_endpoint": ("1", "ep")}
METRICS = {"coverage": ("coverage_delta_range",0),
           "absolute_point_error": ("median_error_delta_range_m",2),
           "interval_score": ("interval_score_delta_range_m",3)}
RECORDS = ("F70_optical_scores", "F71_reference_fusion", "F72_fresh_scores", "F73_fresh_scores")


def triple(x):
    return tuple(x[k] for k in ("lower_m","median_m","upper_m"))


def mean(a):
    return sum(a)/len(a)


def run(root):
    data, hashes = {}, {}
    for f in RECORDS:
        b=(root/(f+".json")).read_bytes()
        data[f]=json.loads(b)
        hashes[f]=sha256(b).hexdigest()
    f70, f71, f72, f73=(data[f] for f in RECORDS)
    ds = dict(zip(EPISODES, (f70, f72, f73)))
    arms = {i:{**{k:triple(v) for k,v in d["arms"].items()}, "ep": tuple(
        d["endpoint_only_median_m"] + q for q in (-.4, 0, .4))}
        for i,d in ds.items()}
    result={}
    for scheme, (a,b,c) in SCHEMES.items():
        ys=dict(zip(EPISODES, (f71["results"][a]["intersection_chord_m"],
            f72["reference_and_scores"][b]["target_range_m"],
            f73["reference_and_scores"][c]["target_range_m"])))
        longest=max(EPISODES, key=lambda i: ys[i][1]-ys[i][0])
        report={}
        for metric, (field, idx) in METRICS.items():
            rows={}
            for name,(j,k) in PAIRS.items():
                e={i:summarize(arms[i][j],arms[i][k],*ys[i])[field] for i in EPISODES}
                lo,hi=map(mean,zip(*e.values()))
                remaining={i:sum(e[z][1]-e[z][0] for z in EPISODES if z != i)/len(EPISODES)
                           for i in EPISODES}
                # independently probe all corners/midpoints of the product
                # set: exact-label contrasts must remain in each revealed bound.
                for combo in itertools.product(*[(x,mean((x,y)),y) for x,y in ys.values()]):
                    v={i:paired_score(arms[i][j],y)[idx]-paired_score(arms[i][k],y)[idx]
                       for i,y in zip(EPISODES,combo)}
                    truth=mean(list(v.values()))
                    for i,value in v.items():
                        rlo,rhi=(mean([value if z==i else e[z][t] for z in EPISODES])
                                 for t in (0,1))
                        assert lo-1e-8<=rlo<=truth+1e-8 and truth-1e-8<=rhi<=hi+1e-8
                        assert abs(rhi-rlo-remaining[i])<1e-8
                rows[name]=dict(episode_contrast_bounds=e, mean_contrast_bound=[lo,hi],
                                remaining_width_after_exact_label=remaining,
                    strict_sign_possible_after_label={i:[
                        sign for sign,t in ((-1,1),(1,0))
                        if sign*mean([e[z][1-t] if z==i else e[z][t] for z in EPISODES])>1e-9
                    ] for i in EPISODES})
            blind=mean([r["mean_contrast_bound"][1]-r["mean_contrast_bound"][0] for r in rows.values()])
            pick={i:mean([r["remaining_width_after_exact_label"][i] for r in rows.values()]) for i in EPISODES}
            best=min(pick.values())
            report[metric]=dict(contrasts=rows, no_reveal_mean_width=blind,
                each_candidate_mean_width=pick, all_optimal=[i for i in EPISODES if abs(pick[i]-best)<1e-9],
                uniform_one_label_expected_width=mean(list(pick.values())),
                longest_target_one_label_width=pick[longest], optimal_mean_width=best)
        result[scheme]=dict(target_ranges_m=ys, longest_target=longest, metrics=report)
    return dict(source_sha256=hashes, result=result,
                audit="27 constructed positions per scheme and contrast, all three reveal choices; no revealed labels or population claims.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=Path("results/pedroam_calibration"))
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.input),indent=2,allow_nan=False)+"\n")
