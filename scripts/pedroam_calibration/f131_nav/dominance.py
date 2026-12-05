"""Arithmetic controls for the fixed three-action F129–F130 selector."""
import json,sys
from pathlib import Path
R=Path(sys.argv[1])/'results/pedroam_calibration'
F=['F127_static_score_30ms.json','F127_dog_like_score_30ms.json','F129_scores.json']
d=[json.loads((R/f).read_text()) for f in F]
m=d[2]['decision']['metrics']
cols=('curvature_proxy_m2','scatter_proxy_m2')
gap={k:m['outer_only'][k]-m['after'][k] for k in cols}
assert all(x>0 for x in gap.values())
arms=['near_before','near_after','outer_only'];result=[]
for q in ['-100','-50','50','100']:
 entries=[{a:t['scores_m_by_arm'][a][q] for a in arms} for t in d]
 mean=lambda z:sum(z)/len(z)
 r=dict(reference_shift_ms=int(q),selection_oracle_gain_m=mean([e['outer_only']-min(e.values()) for e in entries]),
        always_late_gain_m=mean([e['outer_only']-e['near_after'] for e in entries]),
        always_early_gain_m=mean([e['outer_only']-e['near_before'] for e in entries]),
        oracle_choices=[min(e,key=e.get) for e in entries],
        dynamic_outer_gain_vs_after_m=entries[-1]['near_after']-entries[-1]['outer_only'])
 result.append(r)
o=dict(input_files=F,outer_minus_after_components=gap,nonnegative_reweighting_cannot_choose_outer=True,
       three_recording_reference_sensitivity=result,scope='prior scored cases, no fit or new independent data')
Path(sys.argv[2]).write_text(json.dumps(o,indent=2,sort_keys=True)+'\n')
print(o)
