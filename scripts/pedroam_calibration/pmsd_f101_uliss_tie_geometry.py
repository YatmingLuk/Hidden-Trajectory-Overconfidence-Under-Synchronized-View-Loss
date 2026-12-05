"""Transfer F100's unchanged centering diagnostic to original ULISS S2 holdout."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

from pmsd.design import Grid, block, offsets, paired_score
from .pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from .pmsd_f57_p03_reveal import BASE, R, digest, read
from .pmsd_f100_tie_geometry import design
from scripts.pmsd_native_sequence_pilot import ARCHIVE, README, EXPECTED, batch_predict, model_fit, setup, take_uliss, training, windows
from scripts.pmsd_real_neural_pilot import padded, score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight
from scripts.uliss_external_score import cohorts, prepare
from scripts.uliss_moving_score import moving_align
from scripts.vienna_score import NS, cells, nearest, target

BRANCHES=['original_tie','alternative_tie','alternative_B_only_fixed_A']


def raw_windows(data,old):
    g,a,r,pe,re,acc,eligible,dual,_,_=data
    out=[]
    for s in sorted(eligible):
        i,j=(nearest(g,int(t)) for t in (s,s+24*NS))
        if i is None or j is None:
            continue
        grid=Grid(s,s+24*NS,NS)
        origin=pe[i]
        chord=pe[j]-origin
        length=np.linalg.norm(chord)
        if length<2:
            continue
        u=chord/length
        av=cells(g,(pe-origin)@u-(g-s)/(24*NS)*length,grid)
        bv=cells(a,acc,grid)
        W=block(grid,10)
        os=offsets(grid,W,{j:tuple(v) for j,v in bv.items()})
        sh={k:os[k][0] for k in sorted(os) if -k in os}
        if not sh:
            continue
        assert s in dual
        y=float(target(r,re,s+12*NS,origin,u)-length/2)
        x,q=old[len(out)]
        assert y==q and list(x)==[0,*sh]
        out.append((grid,av,bv,sh,W,y,list(sh)))
    assert len(out)==len(old)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('uliss','archive','readme','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--emit-fits',action='store_true',help='Include per-fit aggregate arm scores (F104).')
    a=p.parse_args()
    assert digest(a.archive)==ARCHIVE and digest(a.readme)==README
    keep=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']
    orig=take_uliss(a.uliss,(4,5,6),keep,'S2')
    assert list(orig)==['TEST_04','TEST_05','TEST_06'] and sum(map(len,orig.values()))==26
    packed={}
    counts={}
    for n in (4,5,6):
        who,k=cohorts(n)
        assert who=='S2'
        kwargs=dict(align=moving_align,guard_early=True) if n!=6 else {}
        frame,d=prepare(a.uliss,n,**kwargs)
        assert frame['gate']=='pass'
        packed[k],counts[k]=design(orig[k],raw_windows(d,orig[k]))
        print(k,counts[k],flush=True)
    result=dict(archive_sha256=ARCHIVE,readme_sha256=README,original_windows={k:len(v) for k,v in orig.items()},
                branches=BRANCHES,arm_order=['centered_B','earlier_B','later_B'],
                metrics=['coverage','width_m','point_mae_m','interval_score_m'],support_by_magnitude=counts)
    pad=R/'F47_three_block_calibration.json'
    assert digest(pad)==F47_SHA
    with (R/'F48_grouped_holdout_scores.csv').open(newline='') as f:
        rows={(int(r['seed']),r['architecture'],r['recipe'],r['sign'],r['arm']):r
              for r in csv.DictReader(f) if r['panel']=='ULISS_S2'}
    assert len(rows)==48
    extra={}
    assert preflight(a.vienna,extra)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    src={n:windows(setup(a.vienna,n),keep['vienna_r16']['archived_support'][n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,extra)}
    v=0
    agg=defaultdict(list)
    fit=[]
    for h in read(pad)['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        m=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(m)==h['state_sha256']
        before=batch_predict(m,sum(orig.values(),[]),'full')
        for tag,k in [('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m'),('three_block','three_group_pad_m')]:
            old=score(before,h[k])
            for side in ('earlier','later'):
                for arm in ('sync','shifted'):
                    row=rows[(*key,side,arm)]
                    assert int(row['test_windows'])==26
                    np.testing.assert_allclose(old[side][arm],[float(row[f'{tag}_{q}']) for q in METRICS],atol=1e-8,rtol=0)
                    v+=1
        for walk,items in packed.items():
            for k,rr in items.items():
                for b,branch in enumerate(BRANCHES):
                    after=batch_predict(m,[(r[b],r[3]) for r in rr],'full')
                    for name,pd in [('raw',0.),('s1_p04',h['s1_p04_pad_m'])]:
                        means=np.mean([[paired_score(padded(z[j],pd),y) for j in (0,-1,1)] for z,y in after],axis=0)
                        agg[walk,key[2],k,branch,name,len(rr)].append(means)
                        if a.emit_fits:
                            fit.append([walk,*key,k,branch,name,len(rr),means.tolist()])
        print('verified frozen fit',*key,flush=True)
    assert v==144
    summary=[]
    for k,val in agg.items():
        assert len(val)==6
        m=np.mean(val,axis=0)
        summary.append([*k,m.tolist(),float(m[1,2]-m[2,2])])
    result.update(verified_original_padded_groups=v,verified_model_states=12,
        summary_columns=['walk','recipe','k_s','branch','pad','windows','means','earlier_minus_later_point_mae_m'],
        summary=summary)
    if a.emit_fits:
        result['fit_columns']=['walk','seed','arch','recipe','k_s','branch','pad','n','means']
        result['fit_rows']=fit
    a.out.write_text(json.dumps(result,allow_nan=False,separators=(',', ':'))+'\n')


if __name__=='__main__':
    main()
