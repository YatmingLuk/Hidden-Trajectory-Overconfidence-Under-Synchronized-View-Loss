"""Separate each local reveal side and evaluate shared versus per-walk timing stress."""
import argparse
from itertools import product
import sqlite3,json
from pathlib import Path
import numpy as np
from . import pmsd_f85_lugano as f
from .pmsd_f84_lugano_readiness import H, get, ns

def run(db,x):
    f.T0=x['anchor']; f.CENTER=np.array(x['center_ns'],dtype=np.int64)
    f.END=int(f.CENTER[-1])+f.STEP//2; f.BG=f.T0+8_000_000_000
    depth=f.observations(db,scan_cap_m=8)[0]
    projected=[]
    for k in (1,5):
        c=int(f.CENTER[k])
        xy=np.median([l[0][1][:2] for t,l in depth if c-f.STEP//2<=t<c+f.STEP//2 and l],axis=0)
        projected.append(float((xy-x['start'])@x['axis']))
    a,b=projected
    baseline=(.5*(a+b)+x['sync_B'])/2
    assert abs(baseline-x['arms']['sync']['center'])<1e-12
    ft=x.get('reference_frame','person_1')
    tracks={'chair':[] , ft:[]}
    for m in get(db,'/tf'):
        for v in m.transforms:
            if v.header.frame_id=='world' and v.child_frame_id in tracks:
                tracks[v.child_frame_id].append((ns(v.header),H(v.transform)))
    base=np.stack([y for _,y in tracks['chair']])
    pivot=base[np.argmin(np.linalg.norm(base[:,:3,3]-np.median(base[:,:3,3],axis=0),axis=1))]
    tr=sorted(tracks[ft],key=lambda a:a[0])
    ts=np.array([t-f.T0 for t,_ in tr],dtype=np.int64)
    xy=np.stack([(pivot[:3,:3].T@(tf[:3,3]-pivot[:3,3]))[:2] for _,tf in tr])
    y=(xy-x['start'])@x['axis']
    t=int(f.CENTER[3])-f.T0
    def value(k):
        c=int(f.CENTER[k])-f.T0
        j=np.flatnonzero((ts>=c-f.STEP//2)&(ts<c+f.STEP//2))
        return float(y[j[np.argmin(abs(ts[j]-t))]])
    prev,nex=value(2),value(4)
    means={'prior_only':((2*prev+b)/3+x['sync_B'])/2,'next_only':((a+2*nex)/3+x['sync_B'])/2,'both':((prev+nex)/2+x['sync_B'])/2}
    means.update(sync=baseline,endpoints=x['arms']['endpoints']['center'],
                 early=x['arms']['early']['center'],late=x['arms']['late']['center'])
    out={}
    for offset in (-200,-67,0,67,200):
        target=np.interp(t+offset*1_000_000,ts,y)
        scores={}
        for k,v in means.items():
            e=float(abs(v-target))
            scores[k]={'point_error_m':e,'covers':e<=.4,'interval_score_m':.8+20*max(0,e-.4)}
        out[str(offset)]=scores
    return out


def summarize(rows):
    """Equal-weight three recordings, with no inferential interval."""
    shifts=list(next(iter(rows.values())))
    names=list(rows)
    result={}
    for arm in ('prior_only','next_only','both','early','late'):
        result[arm]={}
        for ref in ('sync','endpoints'):
            d=[[rows[n][s][arm]['point_error_m']-rows[n][s][ref]['point_error_m'] for s in shifts] for n in names]
            shared=np.mean(d,axis=0)
            independent=np.array(list(product(*d))).mean(axis=1)
            lower=float(np.mean(np.min(d,axis=1))); upper=float(np.mean(np.max(d,axis=1)))
            assert np.isclose(lower,min(independent)) and np.isclose(upper,max(independent))
            result[arm][ref]={'common_shift_means_m':dict(zip(shifts,shared.tolist())),
              'independent_shift_mean_min_max_m':[lower,upper],
              'per_walk_min_max_m':{n:[min(a),max(a)] for n,a in zip(names,d)},
              'nominal_walk_count_improved':sum(a[2]<0 for a in d)}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trip',nargs=4,metavar=('ID','BAG','PRIVATE_LOCK','PRIOR_SCORE'),action='append',required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    rows={}
    for name,bag,lock,prior in args.trip:
        with sqlite3.connect(Path(bag).resolve().as_uri()+'?mode=ro',uri=True) as db:
            scores=run(db,json.loads(Path(lock).read_text())['chosen'])
        previous=json.loads(Path(prior).read_text())['scores_by_reference_stress_ms']
        for s,v in scores.items():
            for arm in ('sync','endpoints','early','late'):
                assert abs(v[arm]['point_error_m']-previous[s]['arms'][arm]['point_error_m'])<1e-12
            assert abs((v['both']['point_error_m']-v['sync']['point_error_m'])-previous[s]['separate_flank_delta_vs_sync_m'])<1e-12
        rows[name]=scores
    assert len(rows)==3
    args.out.write_text(json.dumps({'walks':rows,'effect_m_negative_favors_arm':summarize(rows)},
                        indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
