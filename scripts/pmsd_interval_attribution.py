"""Score center and half-width substitutions, replaying frozen mirrored pairs."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.design import paired_score
from scripts.uliss_external_score import ARCHIVE, README, cohorts, prepare
from scripts.uliss_moving_score import CASES, moving_align
from scripts.vienna_score import EXPECTED, one_rig, setup

COMPARISONS = ("sync_minus_earlier", "sync_minus_later", "later_minus_earlier")
METRIC_IDX = [0, 3]  # coverage, proper interval score


def hybrid(center, width):
    lo, mid, hi = width
    c = center[1]
    return c-(mid-lo), c, c+(hi-mid)


def decompose(a, b, y):
    # Two possible swap orders. Average the marginal contribution over orders.
    s = lambda p: np.asarray(paired_score(p, y))[METRIC_IDX]
    aa, bb, ab, ba = s(a), s(b), s(hybrid(a, b)), s(hybrid(b, a))
    center = ((ab-bb)+(aa-ba))/2
    width = ((ba-bb)+(aa-ab))/2
    total = aa-bb
    np.testing.assert_allclose(center+width, total, atol=1e-10, rtol=1e-10)
    return np.stack([total, center, width])


def attribution(sync, shifts, truth):
    if not shifts or set(shifts)!={-k for k in shifts} or 0 in shifts:
        raise ValueError("non-mirrored offsets")
    pairs = [(shifts[-k], shifts[k]) for k in sorted(shifts) if k>0]
    out = {}
    for label, y in truth.items():
        metrics = [[decompose(sync,e,y), decompose(sync,l,y), decompose(l,e,y)]
                   for e,l in pairs]
        out[label] = (np.mean(metrics, axis=0), np.mean(np.abs(metrics), axis=0))
    return out


def aggregate(panels, expected):
    out = {}
    for label, key in [(0,"0"),("stable_0","stable_0"),(-1,"-1"),(1,"1")]:
        rows = {g:[r["attribution"][0 if label=="stable_0" else label] for r in batch
                   if (1 if label=="stable_0" else label) in r["attribution"]]
                for g,batch in panels.items()}
        sizes = {g:len(rr) for g,rr in rows.items()}
        frozen = expected[key]
        if sizes != frozen["windows_by_group"]:
            raise ValueError("matched panel no longer reproduces frozen counts")
        result, mean_abs = np.mean([np.mean(rr,axis=0) for rr in rows.values()],axis=0)
        e, l = (np.asarray(frozen[k])[METRIC_IDX] for k in COMPARISONS[:2])
        np.testing.assert_allclose(result[:,0,:], [e,l,e-l], atol=1e-10, rtol=1e-10)
        out[key] = dict(windows_by_group=sizes, results=dict(zip(COMPARISONS,result.tolist())),
                        mean_absolute_pair_components=dict(zip(COMPARISONS,mean_abs.tolist())))
    return out


def run(root, vienna):
    result={}
    frozen=json.loads(Path("results/pmsd_mirrored_real_scores.json").read_text())["symmetric_offsets_only"]
    for stage in ("vienna_r16","uliss_r17","uliss_r18"):
        groups={}
        summary={}
        ids=EXPECTED if stage=="vienna_r16" else ((6,) if stage=="uliss_r17" else CASES)
        for n in ids:
            if stage=="vienna_r16":
                group=key=str(n)
                data=setup(vienna,n)
            else:
                group,key=cohorts(n)
                kw=dict(align=moving_align,guard_early=True) if stage=="uliss_r18" else {}
                _,data=prepare(root,n,**kw)
            if data is None or data[-1]["pass" if stage=="vienna_r16" else "gate"]!=(True if stage=="vienna_r16" else "pass"):
                raise ValueError(f"archived admission failed: {stage}/{key}")
            rows=[]
            counts=one_rig(data, collect=rows, mirror_mode="exact", pair_diagnostic=attribution)["counts"]
            if counts != frozen["cohorts"][stage]["archived_support"][key]:
                raise ValueError(f"archived offset counts differ: {stage}/{key}")
            summary[key]=counts
            groups.setdefault(group,[]).extend(rows)
        result[stage]=dict(archived_support=summary, labels=aggregate(groups,frozen["cohorts"][stage]["matched"]))
    return dict(pinned_predictor="R16–R18 fixed Gaussian bridge; no fitting",
                components=["total","center","width"], metrics=["coverage","90pct_interval_score_m"],
                cohorts=result)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("uliss","archive","readme","vienna","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    a=p.parse_args()
    for path,sha in ((a.archive,ARCHIVE),(a.readme,README)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
            raise ValueError("ULISS input differs from frozen SHA-256")
    fresh=json.loads((a.vienna/"r16_manifest.json").read_text())["member_checks"]
    frozen=json.loads(Path("results/round16_vienna_score.json").read_text())["extraction"]["member_checks"]
    if fresh!=frozen:
        raise ValueError("Vienna inputs differ from frozen extraction")
    a.out.write_text(json.dumps(run(a.uliss,a.vienna),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()

