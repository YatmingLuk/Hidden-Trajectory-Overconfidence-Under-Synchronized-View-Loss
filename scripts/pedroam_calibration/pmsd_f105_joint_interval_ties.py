"""Descriptive S9 sign audit on F104 geometry-common real walking support."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean

from .pmsd_f104_fit_tie_interaction import summarize

TIES = ('original_tie', 'alternative_tie')
PADS = ('raw', 's1_p04')
METRICS = ('coverage', 'width_m', 'mae_m', 'interval_score_m')


def signed(arms, side):
    c0, w0, e0, s0 = arms[0]
    c1, w1, e1, s1 = arms[side]
    dc, dw, de, ds = (c0-c1, w0-w1, e0-e1, s0-s1)
    p = w0*e1-w1*e0
    # Equivalent relative-means test, with strictly positive offset denominators.
    assert w1>0 and e1>0
    assert (p<0) == (w0/w1<e0/e1) or abs(p)<1e-12
    return (dc,dw,de,ds,p)


def stats(group):
    values = [(a,b,signed((a,b),1)) for a,b in group]
    phase = Counter()
    for a,b,(dc,dw,de,ds,p) in values:
        phase.update({
            'coverage_lower_sync': dc<0, 'coverage_equal': dc==0,
            'coverage_higher_sync': dc>0, 'sync_below_nominal':a[0]<.9,
            'offset_below_nominal':b[0]<.9, 'sync_full_coverage':a[0]==1,
            'offset_full_coverage':b[0]==1, 'point_error_higher_sync':de>0,
            'P_negative':p<0, 'joint':dc<0 and de>0 and p<0,
            'sync_better_proper_score':ds<0, 'sync_worse_proper_score':ds>0,
        })
    return dict(n=len(group), counts=dict(phase),
        sync_means=list(map(mean,zip(*(a for a,_,_ in values)))),
        offset_means=list(map(mean,zip(*(b for _,b,_ in values)))),
        paired_delta_and_P_means=list(map(mean,zip(*(d for _,_,d in values)))))


def audit(paths):
    parent = summarize(paths)
    root = Path(__file__).resolve().parents[2]
    assert parent == json.loads((root/'results/pedroam_calibration/F104_fit_tie_interaction.json').read_text())
    fit = {}
    for f in paths:
        for w, s, a, r, k, t, p, n, arms in json.loads(f.read_text())['fit_rows']:
            if t not in TIES:
                continue
            key = (w,s,a,r,k,t,p)
            assert key not in fit
            fit[key] = n, arms
    assert len(fit)==1344
    cells = defaultdict(list)
    joints = defaultdict(list)
    flips = defaultdict(Counter)
    for (w,s,a,r,k,t,p), (n,arms) in sorted(fit.items()):
        n0, raw = fit[w,s,a,r,k,t,'raw']
        assert n==n0 and all(x[2]==y[2] for x,y in zip(arms,raw))
        for j,side in ((1,'earlier'),(2,'later')):
            block = arms[0],arms[j]
            if p=='s1_p04':
                # Pad applied to both arms equally: width contrast and point contrast preserved.
                assert abs(signed(arms,j)[1]-signed(raw,j)[1])<1e-10
                assert all(x[0]>=y[0] and x[1]>=y[1] for x,y in zip(arms,raw))
                flips[t,side].update(removed_coverage_gap=(raw[0][0]!=raw[j][0] and arms[0][0]==arms[j][0]),
                                     added_coverage_gap=(raw[0][0]==raw[j][0] and arms[0][0]!=arms[j][0]))
            for dims in ((t,p,'all'),(t,p,side),(t,p,side,a,r),(t,p,'walk',w)):
                cells[dims].append(block)
            dc,_,de,_,pw = signed(arms,j)
            if dc<0 and de>0 and pw<0:
                joints[t,p].append([w,s,a,r,k,side,n])
    return dict(
        f104_inputs_sha256=[sha256(p.read_bytes()).hexdigest() for p in paths],
        fit_branch_pad_rows=len(fit), signed_pairs_per_tie_pad=672, window_count_min_max=[1,7],
        metrics=METRICS, delta_order=['coverage','width_m','mae_m','interval_score_m','P_m2'],
        cells=[dict(cell=d,**stats(x)) for d,x in sorted(cells.items())],
        joint_rows=[{'tie':t,'pad':p,'rows':joints[t,p]} for t in TIES for p in PADS],
        calibrated_coverage_changes=[dict(tie=t,side=s,**c) for (t,s),c in sorted(flips.items())])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('phone','uliss','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(audit((a.phone,a.uliss)),allow_nan=False,separators=(',',':'))+'\n')


if __name__ == '__main__':
    main()
