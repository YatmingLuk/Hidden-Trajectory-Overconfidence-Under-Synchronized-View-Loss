"""Check the published aggregate chain without reading any raw observations."""
import csv, json, math
from itertools import product
from pathlib import Path
r=Path(__file__).resolve().parents[2]/'results/pedroam_calibration'
def j(name):
    return json.loads((r/name).read_text())
def c(name):
    with (r/name).open(newline="") as f:
        return list(csv.DictReader(f))
def n(a,b,tol=1e-8): return math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol)
a=j('F46_P01_aggregate.json')
assert a["p01"]["technical_screen"]["exact_support"]["mirrored_magnitude"]==23
assert a["fused_clock_8_decimals"]["unique_same_rounded_gps_coordinate_count"]==7329
p={(str(x['seed']),x['architecture'],x['recipe']):x for x in j('F47_three_block_calibration.json')['results']}
assert len(p)==12 and sum(x['s1_pad_m']==x['three_group_pad_m'] for x in p.values())==10
a={(x['seed'],x['architecture'],x['recipe'],x['test_panel'],x['paired_sign'],x['arm']):x for x in c('f37_grouped.csv')}
z=c('F48_grouped_holdout_scores.csv')
assert len(a)==len(z)==240
keys=set()
for x in z:
    key=tuple(x[k] for k in ('seed','architecture','recipe','panel','sign','arm'))
    assert key not in keys
    keys.add(key)
    old=a[key]
    assert x['test_windows']==old['test_windows']
    for prefix,prev,m in product(('s1','s1_p04'),('old','extended'),('coverage_fraction','width_m','predictive_median_mae_m','interval_score_m')):
        if (prefix,prev) in {('s1','old'),('s1_p04','extended')}:
            assert n(x[f'{prefix}_{m}'],old[f'{prev}_{m}'])
    assert x['three_block_predictive_median_mae_m']==x['s1_predictive_median_mae_m']
    assert x['three_block_coverage_fraction']==x['s1_coverage_fraction']
    assert int(x['windows_with_any_crossing_vs_s1'])==0
    assert n(x['delta_vs_s1_width_m'],2*(p[key[:3]]['three_group_pad_m']-p[key[:3]]['s1_pad_m']))
print("PASS: 12 frozen fits; 240 paired aggregate rows; no raw inputs used.")
