"""Repeat the matched single-/double-flank point comparison on fixed PedROAM P03."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import torch

from .pmsd_f47_calibration_only import data_windows
from .pmsd_f48_fixed_holdouts import F47_SHA
from .pmsd_f57_p03_reveal import BASE, R, P03_SHA, digest, read, select_all
from .pmsd_f91_tampere_flanks import split
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

ARMS=('earlier_only','later_only','both')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('archive','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert digest(a.archive)==P03_SHA
    orig=data_windows(a.archive,'P03',read(R/'F49_P03_support.json')['members'],31)
    held,support=select_all(a.archive,orig)
    history=read(R/'F57_p03_reveal.json')
    assert len(held)==len(orig)==31 and support==history['support']
    archived={(h['seed'],h['architecture'],h['recipe']):h for h in history['fit_aggregates']}
    examples={k:[] for k in ARMS}
    linear={k:[] for k in ('endpoints',*ARMS)}
    yy=[]
    for i,both,target,known_both,(e,l) in held:
        old,y=orig[i]
        assert y==target
        yy.append(y)
        for name,x in split(old[0],both).items():
            examples[name].append(({**old,0:x},y))
        j,k=np.flatnonzero(np.any(both!=old[0],axis=1))
        left,right=float(both[j,0]),float(both[k,0])
        exact=(l*left+e*right)/(l+e)
        assert abs(exact-known_both)<1e-10
        linear['endpoints'].append(0.)
        linear['earlier_only'].append(left*12/(12+e))
        linear['later_only'].append(right*12/(12+l))
        linear['both'].append(exact)
    labels=np.asarray(yy)
    simple={k:float(np.mean(np.abs(np.asarray(v)-labels))) for k,v in linear.items()}
    assert abs(simple['both']-history['support']['same_reference_two_flank_linear_mae_m'])<1e-12
    pad=R/'F47_three_block_calibration.json'
    assert digest(pad)==F47_SHA
    with (R/'F49_P03_grouped_scores.csv').open(newline='') as f:
        anchors={(int(r['seed']),r['architecture'],r['recipe'],r['sign'],r['arm']):r for r in csv.DictReader(f)}
    assert len(anchors)==48
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    keep=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={n:windows(setup(a.vienna,n),keep[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    fits=[]
    nverify=0
    for h in read(pad)['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        m=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(m)==h['state_sha256']
        base=batch_predict(m,orig,'full')
        for tag,k in [('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m')]:
            sc=score(base,h[k])
            for sign in ('earlier','later'):
                for name in ('sync','shifted'):
                    z=anchors[(*key,sign,name)]
                    assert int(z['windows'])==31
                    np.testing.assert_allclose(sc[sign][name],[float(z[f'{tag}_{q}']) for q in ('coverage','width_m','median_mae_m','interval_score_m')],atol=1e-8,rtol=0)
                    nverify+=1
        b=np.asarray([z[0] for z,_ in base])
        assert np.array_equal(labels,np.asarray([v for _,v in base]))
        e0=np.abs(b[:,1]-labels)
        sync=float(e0.mean())
        for arm,x in examples.items():
            pred=batch_predict(m,x,'full')
            for (z,y),(v,q) in zip(pred,base,strict=True):
                assert y==q and all(z[k]==v[k] for k in z if k!=0)
            q=np.asarray([z[0] for z,_ in pred])
            err=np.abs(q[:,1]-labels)
            mae=float(err.mean())
            if arm=='both':
                assert abs(mae-archived[key]['mae_reveal_m'])<1e-8
                assert abs(mae-sync-archived[key]['delta_mae_m'])<1e-8
            def metrics(q,lim):
                lo,hi=q[:,0]-lim,q[:,2]+lim
                return [float(np.mean((lo<=labels)&(hi>=labels))),float(np.mean(hi-lo)),
                        float(np.mean(hi-lo+20*np.maximum.reduce((lo-labels,labels-hi,np.zeros_like(labels)))))]
            fits.append(dict(seed=key[0],architecture=key[1],recipe=key[2],arm=arm,sync_mae_m=sync,mae_m=mae,
                delta_vs_sync_m=mae-sync,delta_vs_endpoint_m=mae-simple['endpoints'],
                delta_vs_matched_interpolation_m=mae-simple[arm],
                interval_original_pads={k:{'sync':metrics(b,h[k]),'reveal':metrics(q,h[k])} for k in ('s1_pad_m','s1_p04_pad_m')}))
        print('verified frozen fit',*key,flush=True)
    assert nverify==96 and len(fits)==36
    stats={}
    for recipe in plans:
        stats[recipe]={}
        for arm in ARMS:
            these=[x for x in fits if x['recipe']==recipe and x['arm']==arm]
            assert len(these)==6
            stats[recipe][arm]={k:float(np.mean([r[k] for r in these]))
                                for k in ('sync_mae_m','mae_m','delta_vs_sync_m','delta_vs_endpoint_m','delta_vs_matched_interpolation_m')}
    result={'support':support,'verified_padded_groups':nverify,'archive_sha256':P03_SHA,
            'linear_mae_m':simple,'neural_summary_by_recipe':stats,
            'interval_columns':['coverage_fraction','width_m','interval_score_m'],'neural_fits':fits}
    a.out.write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
