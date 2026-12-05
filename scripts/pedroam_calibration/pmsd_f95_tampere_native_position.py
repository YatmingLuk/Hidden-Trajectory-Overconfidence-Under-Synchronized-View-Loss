"""Repeat F94's retained-position control on the untouched F51/F52 Tampere panels."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch
from pmsd.design import Grid
from pmsd.tampere import NS, brackets, reference, xy
from .pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from .pmsd_f56_campus_reveal import PANELS, R, baseline_table, digest, panel, read, source
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import actual_phone, device_panel, embed, nearest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

from statistics import mean
from pmsd.design import paired_score
from .pmsd_f106_retained_interval import center, FROZEN_RADIUS

LABELS=('endpoints','retained_position_cell_centers','retained_position_native_times')


def comparisons(root,phone,rover,orig):
    r,pos,quality=reference(root/rover)
    dev=actual_phone(root/phone,pos[0])
    ref=xy(pos,pos[0])
    g,pe,*_=dev
    lo=max(r[0],g[0],dev[2][0])
    hi=min(r[-1],g[-1],dev[2][-1])
    errors=[]
    times=[]
    for st in range((int(r[0])//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        if st<lo:
            continue
        tm=st+12*NS
        ij=brackets(r,tm,1_250_000_000)
        if ij is None:
            continue
        i,j=ij
        if not quality[i,0]==quality[j,0]==1:
            continue
        yxy=ref[i] if i==j else ref[i]+(ref[j]-ref[i])*((tm-r[i])/(r[j]-r[i]))
        grid=Grid(st,st+24*NS,NS)
        built,_=device_panel(dev,grid,yxy)
        if built is None:
            continue
        A,B,sh,W,u,y=built
        K=sorted(k for k in sh if -k in sh)
        if not K:
            continue
        arms,t=orig[len(errors)]
        assert list(arms)==[0,*K] and t==y and np.array_equal(arms[0],embed(grid,A,B,W,W)[:,:4])
        a=arms[0]
        q=grid.domain.index(grid.q)
        assert not a[q,2] and all(np.array_equal(a[:,[0,2]],z[:,[0,2]]) for z in arms.values())
        observed=np.flatnonzero(a[:,2])
        il=max(observed[observed<q])
        ir=min(observed[observed>q])
        cell=float((a[il,0]*(ir-q)+a[ir,0]*(q-il))/(ir-il))
        ep0,ep1=[nearest(g,t) for t in (grid.start_ns,grid.end_ns)]
        origin=pe[ep0]
        length=np.linalg.norm(pe[ep1]-origin)
        retained=[k for k in range(np.searchsorted(g,st),np.searchsorted(g,grid.end_ns))
                  if grid.index(g[k]) in grid.domain and grid.index(g[k]) not in W]
        i0=max(k for k in retained if g[k]<tm)
        i1=min(k for k in retained if g[k]>tm)
        assert grid.index(g[i0])==grid.domain[il] and grid.index(g[i1])==grid.domain[ir]
        wt=(tm-g[i0])/(g[i1]-g[i0])
        native=((1-wt)*pe[i0]+wt*pe[i1]-origin)@u-length/2
        errors.append([abs(y),abs(cell-y),abs(native-y)])
        times.append([(tm-g[i0])/NS,(g[i1]-tm)/NS])
    assert len(errors)==len(orig)
    return np.asarray(errors),np.asarray(times)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('data','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--emit-equal-width',action='store_true')
    a=p.parse_args()
    checks=source(a.data,False)
    records={}
    controls={}
    for name,((phone,rover),tag,n) in PANELS.items():
        old,info=panel(a.data,phone,rover)
        assert len(old)==n and info==read(R/f'{tag}_support.json')['panels'][name]
        err,t= comparisons(a.data,phone,rover,old)
        records[name]=(old,err)
        controls[name]={'windows':n,'mae_m':dict(zip(LABELS,err.mean(axis=0).tolist())),
                        'native_bracket_distances_s':np.quantile(t,[0,.5,1],axis=0).T.tolist(),
                        'native_interpolation_windows_better_than_endpoints':int(sum(err[:,2]<err[:,0]))}
        print(name,controls[name],flush=True)
    pad=R/'F47_three_block_calibration.json'
    assert digest(pad)==F47_SHA
    anchors=baseline_table()
    sparse={}
    assert preflight(a.vienna,sparse)==read(R.parent/'pmsd_three_arm_fit.json')['source']
    keep=read(R.parent/'pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={n:windows(setup(a.vienna,n),keep[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    v=0
    fits=[]
    same_width=[]
    for h in read(pad)['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        m=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(m)==h['state_sha256']
        for name,(old,err) in records.items():
            orig=batch_predict(m,old,'full')
            padded={}
            for tag,k in [('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m'),('three_block','three_group_pad_m')]:
                sc=score(orig,h[k])
                for side in ('earlier','later'):
                    for mode in ('sync','shifted'):
                        z=anchors[(*key,name,side,mode)]
                        assert int(z['paired_windows'])==len(old)
                        np.testing.assert_allclose(sc[side][mode],[float(z[f'{tag}_{q}']) for q in METRICS],atol=1e-8,rtol=0)
                        v+=1
                padded[tag]=sc
            for mode,side in ([('sync',0),('earlier',-1),('later',1)] if a.emit_equal_width else []):
                for estimator in ('retained_cell','neural_median','endpoint'):
                    cells=[]
                    for (z,y),(payload,truth) in zip(orig,old,strict=True):
                        assert y==truth
                        metrics=[]
                        for k,(_,median_pred,_) in z.items():
                            if not (k==0 if not side else k*side>0):
                                continue
                            c=median_pred if estimator=='neural_median' else center(payload) if estimator=='retained_cell' else 0.
                            metrics.append(paired_score((c-FROZEN_RADIUS,c,c+FROZEN_RADIUS),y))
                        cells.append(list(map(mean,zip(*metrics))))
                    same_width.append([name,*key,mode,estimator,list(map(mean,zip(*cells)))])
            arms={'sync':np.asarray([abs(z[0][1]-y) for z,y in orig])}
            for mode,s in [('earlier',-1),('later',1)]:
                arms[mode]=np.array([np.mean([abs(q[1]-y) for k,q in z.items() if k*s>0]) for z,y in orig])
            for mode,b in arms.items():
                side='later' if mode=='later' else 'earlier'
                ref='sync' if mode=='sync' else 'shifted'
                old_groups={k:x[side][ref] for k,x in padded.items()}
                assert abs(float(b.mean())-old_groups['s1'][2])<1e-10
                fits.append({'panel':name,'seed':key[0],'arch':key[1],'recipe':key[2],'arm':mode,
                    'point_mae_m':float(b.mean()),'delta_vs_sync_m':float(np.mean(b-arms['sync'])),
                    'delta_vs_endpoint_m':float(np.mean(b-err[:,0])),'delta_vs_retained_native_m':float(np.mean(b-err[:,2])),
                    'wins_vs_retained_native':int(sum(b<err[:,2])),'archived_padded_groups':old_groups})
        print('verified frozen fit',*key,flush=True)
    assert v==432 and len(fits)==108
    summary=[]
    for name in records:
        for recipe in plans:
            for arm in ('sync','earlier','later'):
                f=[x for x in fits if (x['panel'],x['recipe'],x['arm'])==(name,recipe,arm)]
                assert len(f)==6
                summary.append(dict(panel=name,recipe=recipe,arm=arm,
                    **{k:float(np.mean([x[k] for x in f])) for k in ('point_mae_m','delta_vs_sync_m','delta_vs_endpoint_m','delta_vs_retained_native_m')},
                    fits_beating_native=int(sum(x['delta_vs_retained_native_m']<0 for x in f))))
    keys=list(fits[0])
    head=json.dumps(dict(controls=controls,fixed_archive_members=checks,verified_padded_groups=v,
                         summary=summary,fit_columns=keys,**({'same_width_rows':same_width} if a.emit_equal_width else {})),indent=2,allow_nan=False)
    lines=[json.dumps([f[k] for k in keys],separators=(',', ':'),allow_nan=False) for f in fits]
    a.out.write_text(head[:-2]+',\n  "fit_rows": [\n    '+',\n    '.join(lines)+'\n  ]\n}\n')


if __name__=='__main__':
    main()
