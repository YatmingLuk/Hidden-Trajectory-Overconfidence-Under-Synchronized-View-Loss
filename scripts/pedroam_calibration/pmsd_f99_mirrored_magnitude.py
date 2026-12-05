"""Compare each mirrored displacement on the same windows, replaying original fits."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
from pmsd.design import paired_score
from .pmsd_f47_calibration_only import data_windows
from .pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from .pmsd_f56_campus_reveal import PANELS, R, baseline_table, panel, source
from .pmsd_f57_p03_reveal import BASE, P03_SHA, digest, read
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_real_neural_pilot import padded, score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight


def support(rows):
    out={}
    for i,(arms,y) in enumerate(rows):
        assert all(-k in arms for k in arms)
        a=arms[0]
        assert not a[11,2] and not a[11,3]
        for k in sorted(n for n in arms if n>0):
            recover=[]
            for x in (arms[-k],arms[k]):
                assert np.array_equal(a[:,[0,2]],x[:,[0,2]]) and not x[11,3]
                s,b=a[:,3]>0,x[:,3]>0
                u=int(sum(~s&b))
                assert u==int(sum(s&~b)) and u>0
                recover.append(u)
            out.setdefault(k,[]).append((i,*recover))
    assert list(sorted(out))==[1,2,3,4]
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('archive','data','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert digest(a.archive)==P03_SHA
    checks=source(a.data,False)
    panels={'p03':data_windows(a.archive,'P03',read(R/'F49_P03_support.json')['members'],31)}
    for name,((phone,rover),tag,n) in PANELS.items():
        raw,metadata=panel(a.data,phone,rover)
        assert len(raw)==n and metadata==read(R/f'{tag}_support.json')['panels'][name]
        panels[name]=raw
    supports={n:support(r) for n,r in panels.items()}
    common={n:set.intersection(*({r[0] for r in x} for x in s.values())) for n,s in supports.items()}
    support_out={n:{'walk_windows':len(panels[n]),'same_windows_all_four':len(common[n]),
       'magnitudes':{k:{'mirrored_windows':len(x),'same_recovered_occupied_count':sum(u==v for _,u,v in x),
                       'earlier_later_mean_recovered_cells':np.asarray(x)[:,1:].mean(axis=0).tolist()}
                     for k,x in s.items()}}
          for n,s in supports.items()}

    pad=R/'F47_three_block_calibration.json'
    assert digest(pad)==F47_SHA
    old=baseline_table()
    with (R/'F49_P03_grouped_scores.csv').open(newline='') as f:
        p03={(int(r['seed']),r['architecture'],r['recipe'],r['sign'],r['arm']):r for r in csv.DictReader(f)}
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    keep=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={n:windows(setup(a.vienna,n),keep[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}

    table=[]
    v=0
    for h in read(pad)['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        model=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(model)==h['state_sha256']
        for name,rows in panels.items():
            pred=batch_predict(model,rows,'full')
            pads=[('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m')]
            if name!='p03':
                pads.append(('three_block','three_group_pad_m'))
            for tag,hk in pads:
                sc=score(pred,h[hk])
                for side in ('earlier','later'):
                    for mode in ('sync','shifted'):
                        if name=='p03':
                            z=p03[(*key,side,mode)]
                            metrics=('coverage','width_m','median_mae_m','interval_score_m')
                            assert len(rows)==int(z['windows'])
                        else:
                            z=old[(*key,name,side,mode)]
                            metrics=METRICS
                            assert len(rows)==int(z['paired_windows'])
                        np.testing.assert_allclose(sc[side][mode],[float(z[f'{tag}_{q}']) for q in metrics],atol=1e-8,rtol=0)
                        v+=1
            for k,rr in supports[name].items():
                groups={'same_magnitude':[i for i,_,_ in rr],
                        'same_recovered_count':[i for i,u,w in rr if u==w],
                        'same_all_four':[i for i,_,_ in rr if i in common[name]]}
                for group,ii in groups.items():
                    if not ii:
                        continue
                    for lbl,pd in [('raw',0.),('s1_p04',h['s1_p04_pad_m'])]:
                        values=np.mean([[paired_score(padded(pred[i][0][j],pd),pred[i][1])
                                            for j in (0,-k,k)] for i in ii],axis=0)
                        d=values[1:]-values[0]
                        denovo=[bool(x[0]>1e-12 and x[2]<-1e-12 and
                                     values[0,1]*values[j+1,2]<values[j+1,1]*values[0,2])
                                for j,x in enumerate(d)]
                        table.append([name,key[0],key[1],key[2],k,group,len(ii),lbl,
                                      values.tolist(),d.tolist(),denovo])
        print('verified frozen fit',*key,flush=True)
    assert v==528

    g=defaultdict(list)
    for row in table:
        n,_,_,recipe,k,grp,num,lbl,means,ds,_=row
        g[n,recipe,k,grp,lbl,num].append((means,ds))
    summary=[]
    for (n,recipe,k,grp,lbl,num),rr in g.items():
        assert len(rr)==6
        avg=np.mean([x[1] for x in rr],axis=0)
        pref=float(avg[0,2]-avg[1,2])
        summary.append([n,recipe,k,grp,lbl,num,avg.tolist(),pref,
                        int(sum(x[1][0][2]<x[1][1][2] for x in rr))])
    out={'verified_archived_score_groups':v,'tampere_member_checks':checks,'p03_archive_sha256':P03_SHA,
         'support':support_out,
         'metric_columns':['coverage','width_m','point_mae_m','interval_score_m'],
         'mean_arm_order':['sync','earlier','later'],
         'delta_arm_order':['earlier_minus_sync','later_minus_sync'],
         'fit_columns':['panel','seed','arch','recipe','magnitude_s','support_group','n','pad',
                        'arm_means','arm_deltas','joint_directions'],
         'summary_columns':['panel','recipe','magnitude_s','support_group','pad','n',
                            'mean_arm_deltas','earlier_minus_later_point_mae_m','fits_favor_earlier'],
         'summary_rows':summary}
    out=publication_view(out,table)
    a.out.write_text(json.dumps(out,separators=(',', ':'),allow_nan=False)+'\n')


def publication_view(out,table):
    # The recovered-count rows duplicate the same-magnitude rows exactly;
    # keep the support witness and the two independent grouping views.
    assert all(s['mirrored_windows']==s['same_recovered_occupied_count']
               for p in out['support'].values() for s in p['magnitudes'].values())
    out['summary_rows']=[r for r in out['summary_rows'] if r[3]!='same_recovered_count']
    counts={}
    for pad in ('raw','s1_p04'):
        counts[pad]={}
        for panel in out['support']:
            w=[r for r in table if r[0]==panel and r[5]=='same_magnitude' and r[7]==pad]
            counts[pad][panel]={'fit_magnitude_groups':len(w),'signed_comparisons':2*len(w),
                               'nonzero_coverage_gap':sum(sum(abs(x[0])>1e-12 for x in r[9]) for r in w),
                               'joint_directions':sum(sum(r[10]) for r in w)}
    out['directional_counts_on_by_magnitude_support']=counts
    del out['fit_columns']
    out['fit_point_columns']=['panel','seed','arch','recipe','magnitude_s','support_group','n',
                             'earlier_minus_sync_m','later_minus_sync_m']
    out['fit_point_rows']=[r[:7]+[r[9][0][2],r[9][1][2]] for r in table
                          if r[7]=='raw' and r[5]!='same_recovered_count']
    return out



if __name__=='__main__':
    main()
