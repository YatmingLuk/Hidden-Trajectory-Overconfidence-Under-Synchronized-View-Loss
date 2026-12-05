"""Recompute F104 from F100/F101 --emit-fits JSON (standard library only)."""
import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parents[2]
BRANCHES = ('original_tie', 'alternative_tie', 'alternative_B_only_fixed_A')
BASES = ('F100_tie_geometry.json', 'F101_uliss_tie_geometry.json')


def summarize(files):
    rows = defaultdict(dict)
    for path, base in zip(files, BASES):
        d = json.loads(path.read_text())
        assert d['arm_order'] == ['centered_B', 'earlier_B', 'later_B']
        assert d['metrics'][2] in ('mae_m', 'point_mae_m')
        assert tuple(d['branches']) == BRANCHES
        assert d.pop('fit_columns') == ['walk','seed','arch','recipe','k_s','branch','pad','n','means']
        fit = d.pop('fit_rows')
        assert d == json.loads((ROOT/'results/pedroam_calibration'/base).read_text())
        raw = {}
        for walk, seed, arch, recipe, k, branch, pad, n, arms in fit:
            key = (walk, seed, arch, recipe, k, branch, n)
            if pad == 'raw':
                assert key not in raw
                raw[key] = [a[2] for a in arms]
        for walk, seed, arch, recipe, k, branch, pad, n, arms in fit:
            key = (walk, seed, arch, recipe, k, branch, n)
            assert raw[key] == [a[2] for a in arms], 'padding changed MAE'
        for (walk, seed, arch, recipe, k, branch, n), (_, early, late) in raw.items():
            cell = rows[(arch,walk,k,seed)].setdefault((branch,n),{})
            assert recipe not in cell
            cell[recipe] = early-late
    by = defaultdict(list)
    for (arch, walk, k, seed), branch_rows in sorted(rows.items()):
        assert len(branch_rows)==3 and len({n for (_,n) in branch_rows})==1
        vals = {(b): (n, v['continuous_only'], v['three_arm']) for (b,n),v in branch_rows.items()}
        for b in BRANCHES:
            n, dc, dt = vals[b]
            by[arch,b].append([walk,k,seed,n,dc,dt,dt-dc])
    output = []
    for arch, b in product(('bigru','transformer'), BRANCHES):
        r = by[arch,b]
        base = by[arch,BRANCHES[0]]
        assert len(r)==84 and [x[:4] for x in r]==[x[:4] for x in base]
        def sign(x): return (x>0)-(x<0)
        d = [x[-1] for x in r]
        walks = {w: [x[-1] for x in r if x[0]==w] for w in sorted({x[0] for x in r})}
        output.append(dict(architecture=arch, branch=b, n=len(r), negative=sum(x<0 for x in d),
             zero=sum(x==0 for x in d), mean_m=mean(d), median_m=median(d),
             n_three_arm_earlier=sum(x[-2]<0 for x in r),
             sign_changes_vs_original=sum(sign(x[-1])!=sign(y[-1]) for x,y in zip(r,base)),
             per_walk={w:{'n':len(v),'negative':sum(x<0 for x in v),'mean_m':mean(v)} for w,v in walks.items()},
             fit_rows=r))
    return {'row_columns':['walk','magnitude_s','seed','window_count','D_continuous_only_m','D_three_arm_m','interaction_m'],
            'groups':output}

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for f in ('phone','uliss','out'):
        p.add_argument(f,type=Path)
    a = p.parse_args()
    a.out.write_text(json.dumps(summarize((a.phone,a.uliss)),allow_nan=False,separators=(',',':'))+'\n')
