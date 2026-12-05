"""Interpolate the same held-out rover flanks used by the F91 neural reveal."""
import argparse
import json
from pathlib import Path
import numpy as np
from scripts.pedroam_calibration.pmsd_f56_campus_reveal import PANELS, collect, panel, source
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("data",type=Path)
parser.add_argument("f91",type=Path)
parser.add_argument("out",type=Path)
args=parser.parse_args()
src=args.data
source(src,False)
out={}
for name,((ph,ro),tag,n) in PANELS.items():
    raw,_=panel(src,ph,ro)
    records,_=collect(src,ph,ro,raw)
    mm=[]
    for i,alt,y,both_reference,dist in records:
        base=raw[i][0][0]
        j,k=np.flatnonzero(np.any(alt!=base,axis=1))
        e,l=map(float,dist)
        v,w=float(alt[j,0]),float(alt[k,0])
        both=(l*v+e*w)/(l+e)
        assert abs(both-both_reference)<1e-10
        mm.append(np.abs(np.array([0,v*12/(12+e),w*12/(12+l),both])-y))
    r=np.mean(mm,axis=0).tolist()
    out[name]={'windows':len(mm),'point_mae_m':dict(zip(['endpoints','earlier_only','later_only','both'],r))}
old=json.loads(args.f91.read_text())
rows=[dict(zip(old['fit_columns'],z,strict=True)) for z in old['fit_rows']]
for name,d in out.items():
    result={}
    for arm in ('earlier_only','later_only','both'):
        group=[a for a in rows if a['panel']==name and a['arm']==arm]
        assert len(group)==12 and all(a['windows']==d['windows'] for a in group)
        assert max(abs(a['endpoint_mae_m']-d['point_mae_m']['endpoints']) for a in group)<1e-12
        v=d['point_mae_m'][arm]
        nn=[a['reveal_mae_m'] for a in group]
        result[arm]={'same_arm_neural_mae_min_max_m':[min(nn),max(nn)],
                      'neural_fits_with_lower_mean_error':sum(a<v for a in nn)}
    d['neural_comparison']=result
args.out.write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
