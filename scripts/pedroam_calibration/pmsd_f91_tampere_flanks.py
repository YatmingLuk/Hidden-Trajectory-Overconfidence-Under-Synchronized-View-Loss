"""Separate the two position insertions on the original F56 Tampere holdouts."""
import argparse
import json
from pathlib import Path
from collections import defaultdict

import numpy as np
import torch

from .pmsd_f48_fixed_holdouts import F47_SHA
from .pmsd_f56_campus_reveal import PANELS, R, baseline_table, collect, digest, panel, read, source
from scripts.pmsd_native_sequence_pilot import EXPECTED, SEEDS, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

ARMS=('earlier_only','later_only','both')


def split(base,both):
    q=11  # index of cell q=12 in the 22 interior rows (cells 1..22)
    diff=np.flatnonzero(np.any(base!=both,axis=1))
    assert len(diff)==2 and diff[0]<q<diff[1]
    arms={}
    for label,j in zip(ARMS,diff,strict=False):
        x=base.copy()
        x[j]=both[j]
        assert np.array_equal(x[:,[1,3]],base[:,[1,3]]) and np.array_equal(x[q],base[q])
        arms[label]=x
    assert np.array_equal(np.where(arms['earlier_only']!=base,arms['earlier_only'],arms['later_only']),both)
    return {**arms,'both':both}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('data','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    checks=source(a.data,False)
    examples={}
    support={}
    for name,((phone,rover),f,n) in PANELS.items():
        raw,original=panel(a.data,phone,rover)
        assert len(raw)==n and original==read(R/f'{f}_support.json')['panels'][name]
        fixed,info=collect(a.data,phone,rover,raw)
        by_arm={m:[] for m in ARMS}
        for i,alt,y,*_ in fixed:
            views,target=raw[i]
            assert target==y
            for m,x in split(views[0],alt).items():
                by_arm[m].append(({**views,0:x},y))
        examples[name]=(raw,[z[0] for z in fixed],by_arm)
        support[name]={'trials':n,'paired_both_sides':len(fixed),'missing_flank':info['missing']}
        print(name,support[name],flush=True)
    assert sum(z['paired_both_sides'] for z in support.values())==21

    frozen=R/'F47_three_block_calibration.json'
    assert digest(frozen)==F47_SHA
    cal={(r['seed'],r['architecture'],r['recipe']):r for r in read(frozen)['results']}
    anchors=baseline_table()
    historical={tuple(z[x] for x in ('panel','seed','architecture','recipe')):z
                for z in read(R/'F56_campus_reveal.json')['fit_aggregates']}
    sparse={}
    assert preflight(a.vienna,sparse)==read(R.parent/'pmsd_three_arm_fit.json')['source']
    src_support=read(R.parent/'pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={n:windows(setup(a.vienna,n),src_support[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    rows=[]
    verified=0

    for seed in SEEDS:
        for arch in ('transformer','bigru'):
            for recipe,train in plans.items():
                c=cal[seed,arch,recipe]
                model=model_fit(arch,'full',seed,*train)
                assert state_digest(model)==c['state_sha256']
                for name,(old,ids,arms) in examples.items():
                    base=batch_predict(model,old,'full')
                    for pad,k in [('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m'),('three_block','three_group_pad_m')]:
                        z=score(base,c[k])
                        for side in ('earlier','later'):
                            for m in ('sync','shifted'):
                                ref=anchors[seed,arch,recipe,name,side,m]
                                metrics=['coverage_fraction','width_m','predictive_median_mae_m','interval_score_m']
                                np.testing.assert_allclose(z[side][m],[float(ref[f'{pad}_{q}']) for q in metrics],rtol=0,atol=1e-8)
                                verified+=1
                    y=np.asarray([base[i][1] for i in ids])
                    q0=np.asarray([base[i][0][0] for i in ids])
                    # Position is chord-detrended at the target, so a linear
                    # endpoint-only point predictor is exactly zero.
                    baseline=np.abs(q0[:,1]-y)
                    endpoint=np.abs(y)
                    h=historical[name,seed,arch,recipe]
                    for arm,x in arms.items():
                        new=batch_predict(model,x,'full')
                        for (z,v),i in zip(new,ids,strict=True):
                            assert v==base[i][1] and all(z[k]==base[i][0][k] for k in z if k!=0)
                        q=np.asarray([z[0] for z,_ in new])
                        err=np.abs(q[:,1]-y)
                        d=err-baseline
                        if arm=='both':
                            assert abs(float(np.mean(d))-h['delta_mae_m'])<1e-8
                        def interval(v,pad):
                            lo,hi=v[:,0]-pad,v[:,2]+pad
                            return [float(np.mean((lo<=y)&(hi>=y))),float(np.mean(hi-lo)),
                                float(np.mean(hi-lo+20*np.maximum.reduce((lo-y,y-hi,np.zeros_like(y)))))]
                        row={'panel':name,'seed':seed,'arch':arch,'recipe':recipe,'arm':arm,'windows':len(ids),
                             'sync_mae_m':float(np.mean(baseline)),'endpoint_mae_m':float(np.mean(endpoint)),
                             'reveal_mae_m':float(np.mean(err)), 'delta_vs_sync_m':float(np.mean(d)),
                             'delta_vs_endpoint_m':float(np.mean(err-endpoint)),
                             'interval_by_original_pad':{k:{'sync':interval(q0,c[k]),'reveal':interval(q,c[k])}
                              for k in ('s1_pad_m','s1_p04_pad_m','three_group_pad_m')}}
                        rows.append(row)
                print('verified fit',seed,arch,recipe,flush=True)
    assert verified==432
    g=defaultdict(list)
    for r in rows:
        g[r['panel'],r['recipe'],r['arm']].append(r)
    summary=[]
    for (panel_name,recipe,arm),rr in g.items():
        assert len(rr)==6
        s0=np.asarray([r['delta_vs_sync_m'] for r in rr])
        e0=np.asarray([r['delta_vs_endpoint_m'] for r in rr])
        summary.append({'panel':panel_name,'recipe':recipe,'arm':arm,
            'mean_delta_vs_sync_m':float(np.mean(s0)),'mean_delta_vs_endpoint_m':float(np.mean(e0)),
            'fit_means_better_than_sync':int(sum(s0< -1e-6)),
            'fit_means_better_than_endpoint':int(sum(e0< -1e-6))})
    columns=list(rows[0])
    fits=[json.dumps([r[k] for k in columns],separators=(',', ':'),allow_nan=False) for r in rows]
    compact=json.dumps({'support':support,'member_checks':checks,'baseline_groups_verified':verified,
        'fit_columns':columns,'interval_columns':['coverage_fraction','width_m','interval_score_m'],
        'walk_recipe_aggregates':summary},indent=2,allow_nan=False)
    a.out.write_text(compact[:-2]+',\n  "fit_rows": [\n    '+',\n    '.join(fits)+'\n  ]\n}\n')



if __name__=='__main__':
    main()
