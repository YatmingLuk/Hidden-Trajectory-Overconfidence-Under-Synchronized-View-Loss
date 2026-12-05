"""Can endpoints of a frozen calibration contrast determine its interval-score sign?"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean

ALPHA = .1
EPS = 1e-9
BASE = Path(__file__).resolve().parents[2]
REL = "results/pedroam_calibration"
SOURCES = {
    "F48": ("F48_grouped_holdout_scores.csv", "test_windows", "_coverage_fraction", 240),
    "F49": ("F49_P03_grouped_scores.csv", "windows", "_coverage", 48),
    "F51": ("F51_grouped.csv", "paired_windows", "_coverage_fraction", 48),
    "F52": ("F52_grouped.csv", "paired_windows", "_coverage_fraction", 96),
}

def bracket(saving, old_cov, tight_cov):
    assert saving>0 and -EPS<=tight_cov<=old_cov+EPS and old_cov<=1+EPS
    return (saving*((1-old_cov)/ALPHA-1), saving*((1-tight_cov)/ALPHA-1))

def direction(lo,hi):
    return "improves" if hi < -EPS else "worsens" if lo > EPS else "undetermined"

def check(root):
    pins={}
    for line in (root/REL/"SHA256SUMS").read_text().splitlines():
        if line:
            sha, name=line.split(maxsplit=1)
            pins[name]=sha
    groups=defaultdict(list)
    all_checks={}
    seen=set()
    for round_,(name,ncol,cov,nexpected) in SOURCES.items():
        p=root/REL/name
        h=hashlib.sha256(p.read_bytes()).hexdigest()
        assert h==pins[f"{REL}/{name}"]
        all_checks[name]=h
        with p.open(newline="") as f:
            rr=[r for r in csv.DictReader(f) if r["arm"] in ("sync","shifted")]
        assert len(rr)==nexpected, (round_,len(rr),nexpected)
        for r in rr:
            panel=r.get("panel","PedROAM_P03")
            ident=(round_,panel,*[r[k] for k in ("recipe","architecture","seed","sign","arm")])
            assert ident not in seen, ident
            seen.add(ident)
            width0=float(r["s1_width_m"])
            width1=float(r["s1_p04_width_m"])
            saving=width0-width1
            cov0=float(r["s1"+cov])
            cov1=float(r["s1_p04"+cov])
            lo,hi=bracket(saving,cov0,cov1)
            observed=float(r["s1_p04_interval_score_m"])-float(r["s1_interval_score_m"])
            assert lo-EPS<=observed<=hi+EPS,(ident,lo,observed,hi)
            code=direction(lo,hi)
            assert code=="undetermined" or direction(observed,observed)==code
            groups[round_,panel,r["recipe"]].append((int(r[ncol]),cov0,cov1,saving,lo,hi,observed,code))
    total=Counter()
    unresolved_observed=Counter()
    panels={}
    for (round_,panel,recipe),rr in groups.items():
        n,c0,c1,s,l,h,d,tag=zip(*rr)
        assert len(set(n))==1 and len(n)==24
        total.update(tag)
        unresolved_observed.update(direction(row[6],row[6]) for row in rr if row[-1]=="undetermined")
        panels.setdefault(round_+":"+panel,{})[recipe]=dict(
            grouped_cells=len(n),windows=n[0],wide_coverage=mean(c0),tight_coverage=mean(c1),
            mean_width_saving_m=mean(s),mean_score_bound_m=[mean(l),mean(h)],mean_observed_score_change_m=mean(d),
            mean_score_direction_from_bounds=direction(mean(l),mean(h)),
            cells_by_bound_direction=dict(Counter(tag)),
            shrinkage_weighted_path_average_miss_rate=ALPHA*(1+sum(d)/sum(s)),
        )
    assert sum(total.values())==432 and len(panels)==9
    return dict(nominal_alpha=ALPHA,total_grouped_cells=sum(total.values()),
                n_panel_recipe_summaries=sum(map(len,panels.values())),
                grouped_cells_by_bound_direction=dict(total),
                unresolved_cells_by_observed_direction=dict(unresolved_observed),
                source_sha256=all_checks, panels=panels)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    # Three limiting cases: all covered, all missed, or a bracket crossing zero.
    assert bracket(2.,1.,1.)==(-2.,-2.)
    assert bracket(2.,0.,0.)==(18.,18.)
    assert direction(*bracket(2.,1.,.8))=="undetermined"
    a.out.write_text(json.dumps(check(BASE),indent=2,allow_nan=False,sort_keys=True)+"\n")

if __name__=="__main__":
    main()
