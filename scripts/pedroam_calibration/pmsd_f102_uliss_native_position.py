"""Exact native-time retained-position baseline on the original ULISS holdout."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
from pmsd.tampere import NS
from .pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from .pmsd_f101_uliss_tie_geometry import (
    ARCHIVE, BASE, R, README, EXPECTED, batch_predict, cohorts, digest, fit_inputs,
    model_fit, moving_align, nearest, preflight, prepare, raw_windows, read, score,
    setup, state_digest, take_uliss, training, windows,
)

BASELINES=('endpoints','retained_cell_centers','retained_native_times')


def controls(data,orig):
    errors=[]
    brackets=[]
    for (grid,_,_,_,w,y,_),(payload,frozen_y) in zip(raw_windows(data,orig),orig,strict=True):
        assert y==frozen_y
        g,_,_,pe,*_=data
        a=payload[0]
        assert all(np.array_equal(x[:,[0,2]],a[:,[0,2]]) for x in payload.values())
        qrow=grid.domain.index(grid.q)
        assert not a[qrow,2]
        present=np.flatnonzero(a[:,2])
        c0=max(present[present<qrow])
        c1=min(present[present>qrow])
        cell=(a[c0,0]*(c1-qrow)+a[c1,0]*(qrow-c0))/(c1-c0)
        s=grid.start_ns
        i,j=[nearest(g,int(t)) for t in (s,grid.end_ns)]
        p=pe[i]
        c=pe[j]-p
        length=np.linalg.norm(c)
        u=c/length
        good=[i for i in range(np.searchsorted(g,s),np.searchsorted(g,grid.end_ns))
              if grid.index(g[i]) in grid.domain and grid.index(g[i]) not in w]
        q=s+12*NS
        lo=max(i for i in good if g[i]<q)
        hi=min(i for i in good if g[i]>q)
        assert grid.index(g[lo])==grid.domain[c0] and grid.index(g[hi])==grid.domain[c1]
        weight=(q-g[lo])/(g[hi]-g[lo])
        pos=(pe[lo]*(1-weight)+pe[hi]*weight-p)@u-length/2
        # Cross-check by interpolating the two separately detrended projections.
        l=(pe[lo]-p)@u-(g[lo]-s)/(24*NS)*length
        h=(pe[hi]-p)@u-(g[hi]-s)/(24*NS)*length
        assert abs(pos-((1-weight)*l+weight*h))<1e-10
        errors.append([abs(y),abs(cell-y),abs(pos-y)])
        brackets.append([(q-g[lo])/NS,(g[hi]-q)/NS])
    assert len(errors)==len(orig)
    return np.asarray(errors),np.asarray(brackets)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('uliss','archive','readme','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert digest(a.archive)==ARCHIVE and digest(a.readme)==README
    keep=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']
    orig=take_uliss(a.uliss,(4,5,6),keep,'S2')
    assert tuple(map(len,orig.values()))==(7,7,12)
    comparison={}
    ctl={}
    for n in (4,5,6):
        _,name=cohorts(n)
        kw=dict(align=moving_align,guard_early=True) if n!=6 else {}
        frame,d=prepare(a.uliss,n,**kw)
        assert frame['gate']=='pass'
        e,t=controls(d,orig[name])
        comparison[name]=e
        ctl[name]={'windows':len(e),'two_native_brackets':len(t),
                   'mae_m':dict(zip(BASELINES,e.mean(axis=0).tolist())),
                   'native_bracket_min_median_max_s':np.quantile(t,[0,.5,1],axis=0).T.tolist(),
                   'retained_beats_endpoint_windows':int(sum(e[:,2]<e[:,0]))}
        print(name,ctl[name],flush=True)
    pad=R/'F47_three_block_calibration.json'
    assert digest(pad)==F47_SHA
    with (R/'F48_grouped_holdout_scores.csv').open(newline='') as f:
        rows={(int(r['seed']),r['architecture'],r['recipe'],r['sign'],r['arm']):r
              for r in csv.DictReader(f) if r['panel']=='ULISS_S2'}
    assert len(rows)==48
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    src={n:windows(setup(a.vienna,n),keep['vienna_r16']['archived_support'][n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    v=0
    table=[]
    for h in read(pad)['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        m=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(m)==h['state_sha256']
        expected={n:batch_predict(m,z,'full') for n,z in orig.items()}
        combined=sum(expected.values(),[])
        for tag,k in [('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m'),('three_block','three_group_pad_m')]:
            z=score(combined,h[k])
            for side in ('earlier','later'):
                for arm in ('sync','shifted'):
                    r=rows[(*key,side,arm)]
                    assert int(r['test_windows'])==26
                    np.testing.assert_allclose(z[side][arm],[float(r[f'{tag}_{q}']) for q in METRICS],atol=1e-8,rtol=0)
                    v+=1
        for n,batch in expected.items():
            errs=comparison[n]
            sync=np.asarray([abs(z[0][1]-y) for z,y in batch])
            for arm,sel in [('sync',0),('earlier',-1),('later',1)]:
                z=sync if sel==0 else np.asarray([np.mean([abs(q[1]-y) for i,q in p.items() if i*sel>0]) for p,y in batch])
                table.append([n,*key,arm,float(z.mean()),float((z-sync).mean()),
                              float((z-errs[:,0]).mean()),float((z-errs[:,2]).mean())])
        print('verified original model',*key,flush=True)
    assert v==144 and len(table)==108
    summary=[]
    by=defaultdict(list)
    for n,_,_,recipe,arm,*metrics in table:
        by[n,recipe,arm].append(metrics)
    for k,values in by.items():
        fit_values=np.asarray(values)
        assert len(fit_values)==6
        summary.append([*k,*fit_values.mean(axis=0).tolist(),
                int(sum(fit_values[:,1]<0)),int(sum(fit_values[:,2]<0)),int(sum(fit_values[:,3]<0)),int(sum((fit_values[:,2]<0)&(fit_values[:,3]<0)))])
    result=dict(archive_sha256=ARCHIVE,readme_sha256=README,verified_F48_padded_groups=v,
                baselines=ctl,fit_rows=table,summary=summary,
                fit_columns=['walk','seed','arch','recipe','arm','mae','vs_sync','vs_endpoint','vs_native'],
                summary_columns=['walk','recipe','arm','mae','vs_sync','vs_endpoint','vs_native',
                                 'nfit_better_sync','nfit_better_endpoint','nfit_better_native','nfit_better_both'])
    a.out.write_text(json.dumps(result,allow_nan=False,separators=(',', ':'))+'\n')


if __name__=='__main__':
    main()
