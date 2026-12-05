"""Carry F106/F108 into the two existing F48 walks, preserving shared windows."""
import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path
from statistics import mean

import torch
from pmsd.design import paired_score
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_reference_reveal import require_members
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import S3, S4, audit
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight
from .pmsd_f48_fixed_holdouts import ARMS, F47_SHA, METRICS, SIDES, parity
from .pmsd_f106_retained_interval import BASE, R, center, read, sha, summarize


def neural_same_width(pred, mode, pad):
    cells=[]
    for z,y in pred:
        keys=[0] if mode==0 else [k for k in z if mode*k>0]
        assert keys
        scores=[]
        for k in keys:
            m=z[k][1]
            v=paired_score((m-pad,m,m+pad),y)
            assert abs(v[3]-(2*pad+20*max(0.,abs(m-y)-pad)))<1e-10
            scores.append(v)
        cells.append(list(map(mean,zip(*scores))))
    return list(map(mean,zip(*cells)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('data','vienna','out'):
        ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    f106=read(R/'F106_retained_interval.json')
    radius=f106['retained_radius_m']
    ep_radius=f106['endpoint_radius_m']
    d=read(BASE/'results/pmsd_tampere_shared_support.json')
    require_members(a.data,'f11_manifest.json',d['manifest']['member_checks'])
    data={}
    for run,n in ((S3,33),(S4,13)):
        fixed={}
        assert audit(a.data,run,collect_fixed=fixed)==d['walks'][run]
        assert set(fixed)=={'pixel','oneplus'} and all(len(v)==n for v in fixed.values())
        assert all(list(x)==list(y) for (x,_),(y,_) in zip(fixed['pixel'],fixed['oneplus'],strict=True))
        data.update({run+'/'+phone:v for phone,v in fixed.items()})
    simple={p:dict(n=len(x),retained=summarize(x,radius,center),
        endpoint_native_radius=summarize(x,ep_radius,lambda _:0.),
        endpoint_equal_radius=summarize(x,radius,lambda _:0.)) for p,x in data.items()}
    anchor=R/'F48_grouped_holdout_scores.csv'
    with anchor.open() as f:
        archived={(int(r['seed']),r['architecture'],r['recipe'],r['panel'],r['sign'],r['arm']):r
            for r in csv.DictReader(f) if r['panel'] in data}
    assert len(archived)==192
    fit_archive=R/'F47_three_block_calibration.json'
    assert sha(fit_archive)==F47_SHA
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    support=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={k:windows(setup(a.vienna,k),support[k]) for k in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    fitrows=[]
    checks=0
    for h in read(fit_archive)['results']:
        seed,arch,recipe=h['seed'],h['architecture'],h['recipe']
        key=(seed,arch,recipe)
        m=model_fit(arch,'full',seed,*plans[recipe])
        assert state_digest(m)==h['state_sha256']
        for p,inputs in data.items():
            preds=batch_predict(m,inputs,'full')
            orig=score(preds,h['s1_pad_m'])
            parity(orig,archived,key,p,'s1')
            assert all(int(archived[(*key,p,side,arm)]['test_windows'])==len(inputs) for side in SIDES for arm in ARMS)
            checks+=4
            for tag,sgn in [('sync',0),*SIDES.items()]:
                old=orig[tag if sgn else 'earlier']['shifted' if sgn else 'sync']
                new=neural_same_width(preds,sgn,radius)
                assert abs(old[2]-new[2])<1e-12 and abs(new[1]-2*radius)<1e-12
                fitrows.append([p,seed,arch,recipe,tag,list(old),new])
        print('verified frozen fit',*key,flush=True)
    assert checks==192
    agg=defaultdict(list)
    for p,seed,arch,recipe,tag,old,new in fitrows:
        agg[p,recipe,tag].append((old,new))
    rows=[]
    for (p,r,t),v in sorted(agg.items()):
        assert len(v)==6
        old,new=(list(map(mean,zip(*[x[j] for x in v]))) for j in range(2))
        rows.append([p,r,t,old,new])
    a.out.write_text(json.dumps(dict(source_sha256={p.name:sha(p) for p in (anchor,fit_archive,R/'F106_retained_interval.json')},
        retained_radius_m=radius,endpoint_radius_m=ep_radius,verified_original_score_groups=checks,
        metrics=METRICS,simple=simple,aggregate_columns=['panel','recipe','arm','original_s1','same_width'],
        aggregate_rows=rows,fit_columns=['panel','seed','architecture','recipe','arm','original_s1','same_width'],
        fit_rows=fitrows),allow_nan=False,separators=(',',':'))+'\n')


if __name__=='__main__':
    main()
