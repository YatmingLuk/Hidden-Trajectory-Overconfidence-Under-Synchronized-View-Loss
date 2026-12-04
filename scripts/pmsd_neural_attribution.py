"""Apply the real-data interval attribution to archived R02 neural predictions."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from pmsd.design import paired_score
from scripts.pmsd_interval_attribution import attribution


def replay(path, summary):
    groups = defaultdict(lambda: defaultdict(dict))
    score_ref = {}
    frozen = json.loads(summary.read_text())
    for r in frozen["results"]:
        score_ref[(r["world"],r["model"],r["k_side"],r["seed"])] = r
    with gzip.open(path,"rt",newline="") as stream:
        for r in csv.DictReader(stream):
            arm = r["arm"]
            if arm == "sparse":
                continue
            w,m,k,s,t = r["world"],r["model"],int(r["k"]),int(r["seed"]),int(r["trip"])
            datum = tuple(float(r[x]) for x in ("lower","median","upper"))
            y = float(r["truth"])
            slot = groups[w,m,s][t]
            if k in slot or (k==0)!=(arm=="sync") or arm not in ("sync","offset"):
                raise ValueError("duplicate or mislabelled signed arm")
            score = paired_score(datum,y)
            np.testing.assert_allclose(score,[float(r[x]) for x in ("cover","width","ae","interval_score")],
                                       atol=1e-12,rtol=1e-12)
            slot[k]=(datum,y,score)
    effects = defaultdict(dict)
    for (w,m,s),trips in sorted(groups.items()):
        attribution_rows=[]
        metric_rows=[]
        for t,rows in sorted(trips.items()):
            b,y,b_score = rows[0]
            if not any(k<0 and -k in rows for k in rows):
                raise ValueError("missing signed support")
            if any(v[1]!=y for v in rows.values()):
                raise ValueError("different truth within trip")
            shifts = {k:v[0] for k,v in rows.items() if k and -k in rows}
            detail, abs_detail = attribution(b,shifts,{0:y})[0]
            # Original support may be asymmetric; verify it before restricting.
            both = []
            full = []
            for sign in (-1,1):
                base=np.asarray(b_score)
                full.append(base-np.mean([v[2] for k,v in rows.items() if k*sign>0],axis=0))
                off=np.mean([rows[k][2] for k in shifts if k*sign>0],axis=0)
                both.append(np.stack([base,off]))
            attribution_rows.append([detail,abs_detail])
            metric_rows.append([both,full])
        n=len(trips)
        pair_scores = np.mean([x[0] for x in metric_rows],axis=0)
        original = np.mean([x[1] for x in metric_rows],axis=0)
        average, absolute = np.mean(attribution_rows,axis=0)
        for i,sign in enumerate((-1,1)):
            ref=score_ref[w,m,sign,s]
            if n!=ref["n"]:
                raise ValueError("archived trip count changed")
            np.testing.assert_allclose(original[i],[ref["delta_sync_minus_offset"][k]
                 for k in ("cover","width","ae","interval_score")],atol=1e-10,rtol=0)
            b,o=pair_scores[i]
            np.testing.assert_allclose((b-o)[[0,3]],average[i,0],atol=1e-10,rtol=0)
            cross=float(b[1]*o[2]-o[1]*b[2])
            if m=="endpoint" and not (np.all(average==0) and np.all(absolute==0)):
                raise ValueError("endpoint changed with mask")
            effects[w,m,sign][s] = dict(trips=n,sync=b.tolist(),shifted=o.tolist(),
                                          delta=(b-o).tolist(),cross_product_m2=cross,
                                          attribution=average[i].tolist(),abs_attribution=absolute[i].tolist())
    out=[]
    for (w,m,sign),res in sorted(effects.items()):
        if sorted(res)!=sorted(frozen["seeds"]):
            raise ValueError("archived seed set changed")
        mean={k:np.mean([a[k] for a in res.values()],axis=0).tolist()
              for k in ("sync","shifted","delta","attribution","abs_attribution")}
        b,o=mean["sync"],mean["shifted"]
        cross=b[1]*o[2]-o[1]*b[2]
        d=mean["delta"]
        out.append(dict(world=w,model=m,sign=sign,by_training_seed=res, mean=mean,
                        cross_product_from_mean_arms_m2=cross,
                        raw_joint_directions=(d[0]<0<d[2] and cross<0)))
    return dict(scope="Archived R02 synthetic neural + endpoint prediction replay; no fit or formal inference",
                source_gzip_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                scores="coverage,width_m,absolute_error_m,interval_score_m",
                attribution_rows="total,center,half_widths",
                attribution_cols="coverage,interval_score_m", arms=out)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--scores",type=Path,required=True)
    p.add_argument("--summary",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(replay(a.scores,a.summary),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()

