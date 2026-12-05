"""Exact-label value on five frozen optical episodes, separately by comparison."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import mean

from scripts.pedroam_calibration.pmsd_f70_optical_score import summarize
from scripts.pedroam_calibration.pmsd_f74_annotation_budget import PAIRS, triple

SOURCES = {
    '70': 'F70_optical_scores.json', '71': 'F71_reference_fusion.json',
    '72': 'F72_fresh_scores.json', '73': 'F73_fresh_scores.json',
    '75': 'F75_third_view_scores.json', '80': 'F80_terrace.json',
    '81': 'F81_terrace.json',
}
NAMES = ('F70_F71','F72','F73_F75','F80','F81')
FAMILIES = {
    'synchronization': ['sync_minus_earlier','sync_minus_later'],
    'endpoint': ['earlier_minus_endpoint','later_minus_endpoint'],
}
METRICS = ('median_error_delta_range_m','interval_score_delta_range_m')
EPS=1e-9


def audit(root):
    src={k:(root/v).read_bytes() for k,v in SOURCES.items()}
    d={k:json.loads(v) for k,v in src.items()}
    ds=dict(zip(NAMES,(d['70'],d['72'],d['73'],d['80']['results'],d['81']['scores'])))
    p={n:{**{k:triple(v) for k,v in s['arms'].items()},
          'ep':tuple(s['endpoint_only_median_m']+x for x in (-.4,0,.4))}
       for n,s in ds.items()}
    ys={}
    for protocol in ('nominal','published_spatial_stress'):
        stress=protocol!='nominal'
        r=[]
        r.append(d['71']['results']['0.25' if stress else '0.0']['intersection_chord_m'])
        r.append(d['72']['reference_and_scores']['C6_only_plus_0p25m' if stress else 'C6_only_nominal']['target_range_m'])
        r.append(d['75']['domains']['0.25' if stress else '0']['plus_C2']['target_range_m'])
        for rec, nominal in (('80','heldout_view_envelope'),('81','heldout_camera_envelope')):
            r.append(ds['F'+rec]['reference_and_scores']['envelope_plus_0p30m' if stress else nominal]['target_range_m'])
        ys[protocol]=dict(zip(NAMES,r))
    ys['terrace_first_adjacent_frame']=dict(ys['nominal'],F80=ds['F80']['reference_and_scores']['heldout_plus_minus_2_frames']['target_range_m'])
    replay={}
    for protocol,labels in ys.items():
        rows={}
        for name,(a,b) in PAIRS.items():
            stats={}
            for n, (l,h) in labels.items():
                u,v=p[n][a][1],p[n][b][1]
                bound=summarize(p[n][a],p[n][b],l,h)
                # Independent algebra: |y-u|-|y-v| is monotone (or flat).
                direct=sorted(abs(y-u)-abs(y-v) for y in (l,h))
                assert all(abs(x-y)<EPS for x,y in zip(direct,bound[METRICS[0]]))
                assert max(map(abs,direct))<=abs(u-v)+EPS
                stats[n]={
                    'point_ceiling_any_truth_m':abs(u-v),
                    'point_ceiling_current_reference_m':max(map(abs,direct)),
                    'point_tie_m':(u+v)/2 if abs(u-v)>EPS else None,
                    'point_tie_inside_reference':l<=(u+v)/2<=h if abs(u-v)>EPS else None,
                    **{m:bound[m] for m in METRICS}}
            mrows={}
            for m in METRICS:
                ranges={n:v[m] for n,v in stats.items()}
                lo,hi=(mean(r[j] for r in ranges.values()) for j in (0,1))
                def could_resolve(which, sign):
                    e=1 if sign<0 else 0
                    return sign*mean(r[1-e if z in which else e] for z,r in ranges.items())>EPS
                feasible={}
                for sign in (-1,1):
                    for budget in range(len(NAMES)+1):
                        choices=[c for c in combinations(NAMES,budget) if could_resolve(c,sign)]
                        if choices:
                            feasible[str(sign)]=dict(minimum_ideal_labels=budget,groups=choices)
                            break
                mrows[m]={
                    'before':[lo,hi],
                    'conditional_minimum_label_sets_by_sign':feasible,
                    'width_removed_by_exact_label':{n:(r[1]-r[0])/len(NAMES) for n,r in ranges.items()},
                    'strict_sign_possible_after_one_exact_label':{
                       n:[sign for sign,e in ((-1,1),(1,0))
                          if sign*mean(r[1-e if n==z else e] for z,r in ranges.items())>EPS]
                       for n in NAMES}}
            rows[name]=dict(episodes=stats,metrics=mrows)
        families={}
        for name, contrasts in FAMILIES.items():
            metrics={}
            for m in METRICS:
                gain={n:mean(rows[c]['metrics'][m]['width_removed_by_exact_label'][n] for c in contrasts) for n in NAMES}
                initial=mean(rows[c]['metrics'][m]['before'][1]-rows[c]['metrics'][m]['before'][0] for c in contrasts)
                metrics[m]=dict(mean_initial_width=initial,
                                mean_width_removed=gain,
                                best=[n for n in NAMES if gain[n]>=max(gain.values())-EPS],
                                best_remaining=initial-max(gain.values()))
            families[name]=metrics
        replay[protocol]=dict(reference_ranges_m=labels,contrasts=rows,families=families)
    return dict(source_sha256={SOURCES[k]:sha256(v).hexdigest() for k,v in src.items()}, n_episodes=len(NAMES),
                scope='Fixed predictions, equal descriptive episode weights, product support sets; no new independent labels or population sampling.',
                results=replay)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(audit(a.root),indent=2,allow_nan=False)+'\n')
