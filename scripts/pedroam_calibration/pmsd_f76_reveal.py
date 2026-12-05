"""S8 optical local-evidence control; keep q hidden and B unchanged."""
import argparse
import json
import itertools
from pathlib import Path
from statistics import mean
import numpy as np
from scripts.pedroam_calibration.pmsd_f70_optical_score import interpolate, score_fixture
from scripts.pedroam_calibration.pmsd_f71_reference_fusion import intersect, limit

def clearance(f72, f73, f75):
    y=f72['reference_and_scores']['C6_only_nominal']['target_range_m'][1]
    c=f72['arms']['0']['upper_m']-y
    ranges={k:v['target_range_m'] for k,v in f75['domains']['0'].items()}
    arms=list(f73['arms'].values())
    x=f73['endpoint_only_median_m']
    arms.append({'lower_m':x-.4,'upper_m':x+.4})
    intersection=[max(a['lower_m'] for a in arms),min(a['upper_m'] for a in arms)]
    return dict(archive_nominal_sync_scale_s=.05,
          F72_earlier_shift_right_label_clearance_m=c,
          F72_required_forward_speed_at_50ms_mps=c/.05,
          F72_full_chord_mean_speed_mps=f72['common_chord_m']/4,
          F73_F75_all_arm_common_coverage_interval_m=intersection,
          F73_F75_clearances_m={k:[lo-intersection[0],intersection[1]-hi] for k,(lo,hi) in ranges.items()})


def run(f, r, third):
    q=f['scorer_fixture']; lock=q['lock']; at=lock['target']
    s,e=lock['endpoints']; W=set(lock['sync_hide'])
    left,right=r['reveal_frames']
    assert left<at<right and set(r['reveal_frames'])<W and r['hidden_frame']==at and at in W
    assert s<left<right<e and r['reveal_view']=='A'
    pred=score_fixture(q)
    a={int(k):v for k,v in q['input_A_along_m'].items() if int(k) not in W}
    b={int(k):v for k,v in q['input_B_along_m'].items()}
    bn,bframes=interpolate(b,W,at)
    an,aframes=interpolate(a,set(),at)
    old=mean((an,bn)); h=lock['half_width_m']
    assert abs(old-pred['arms']['0']['median_m'])<1e-10
    new=list()
    points=r['reveal_position_m']; ranges=r['reveal_position_range_m']
    for u,v in itertools.product(*ranges):
        a1,frames=interpolate({**a,left:u,right:v},set(),at)
        assert frames==[left,right] and at not in a
        new.append(mean((a1,bn)))
    nominal=mean((interpolate({**a,left:points[0],right:points[1]},set(),at)[0],bn))
    lo,hi=min(new),max(new)
    assert lo<=nominal<=hi
    poly={c:[np.array(x) for x in v] for c,v in third['reference_polygons_chord_m'].items()}
    two=intersect(poly['C4'],poly['C2'])
    target={'F75_nominal':limit(intersect(two,poly['C6']),0),'C4_C2_only':limit(two,0),
            'F75_spatial_stress':r['F75_spatial_stress_target_m']}
    out={}
    for key,(x,y) in target.items():
        def err(c,t): return abs(c-t)-abs(old-t)
        d=[err(c,t) for t in (x,y,*[p for p in (lo,hi,old) if x<=p<=y])
           for c in (lo,hi,min(hi,max(lo,t)))]
        dn=[err(nominal,t) for t in (x,y,*[p for p in (old,nominal) if x<=p<=y])]
        out[key]=dict(target_range_m=[x,y],reveal_minus_base_error_range_m=[min(d),max(d)],
            at_nominal_reveal_positions_error_range_m=[min(dn),max(dn)],
            baseline_covers_entire_target=(old-h<=x<=y<=old+h),
            reveal_covers_entire_target_for_all_reveal_positions=(hi-h<=x<=y<=lo+h),
            error_tie_of_nominal_prediction_m=(nominal+old)/2)
    return dict(original_m=old,reveal_nominal_m=nominal,reveal_center_range_m=[lo,hi],original_A_bracket=aframes,
                reveal_A_bracket=[left,right],unchanged_B_bracket=bframes,width_m=2*h,result=out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('results/pedroam_calibration'))
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    names=('F73_fresh_fixture','F76_reveal_fixture','F75_third_view_fixture')
    raw=[json.loads((a.root/f'{n}.json').read_text()) for n in names]
    result=run(*raw)
    obs=[json.loads((a.root/f'{n}.json').read_text()) for n in
        ('F72_fresh_scores','F73_fresh_scores','F75_third_view_scores')]
    result['label_only_timing_context']=clearance(*obs)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
