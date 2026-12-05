"""Label-only P03 native reference-clock replay with frozen predictions and interval pads."""
import argparse
import csv
import json
import zipfile
from pathlib import Path

import numpy as np
import torch

from pmsd.design import Grid
from pmsd.tampere import NS, brackets, xy
from .pmsd_f47_calibration_only import data_windows
from .pmsd_f48_fixed_holdouts import F47_SHA
from .pmsd_f57_p03_reveal import BASE, R, P03_SHA, digest, read, read_matches
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_pedroam_calibration_support import phone, ref, nearest
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import device_panel, embed
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight


def native_targets(archive, frozen, orig):
    gn, = [k for k in frozen if '/gnsslogger/' in k]
    motion, = [k for k in frozen if '/sensorlogger/' in k]
    rpname, = [k for k in frozen if k.startswith('reference/P03/')]
    with zipfile.ZipFile(archive) as z:
        g, raw, a, acc, _ = phone(z,gn,motion)
        rt, rm, _ = ref(z,rpname)
        records,_=read_matches(z,rpname)
    native_ref=np.array([records[t][0] for t in rt],dtype=np.int64)
    assert np.all(np.diff(native_ref)>0)
    pe, rp = xy(raw,rm[0]), xy(rm,rm[0])
    dev = (g,pe,a,acc,0.)
    tmin = max(g[0],a[0],rt[0])
    tmax = min(g[-1],a[-1],rt[-1])
    targets=[]
    for s in range((int(tmin)//NS+31)*NS,int(tmax)-24*NS+1,24*NS):
        target=s+12*NS
        grid=Grid(s,s+24*NS,NS)
        b=brackets(rt,target,1_250_000_000)
        if b is None:
            continue
        i,j=b
        r=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((target-rt[i])/(rt[j]-rt[i]))
        panel,_=device_panel(dev,grid,r)
        if panel is None:
            continue
        A,B,sh,w,u,y=panel
        ks=[k for k in sh if -k in sh]
        if not ks:
            continue
        orig_arms,orig_y=orig[len(targets)]
        assert y==orig_y and list(orig_arms)==[0,*ks]
        assert np.array_equal(orig_arms[0],embed(grid,A,B,w,w)[:,:4])
        ep0,ep1=[nearest(g,t) for t in (grid.start_ns,grid.end_ns)]
        origin=pe[ep0]
        length=np.linalg.norm(pe[ep1]-origin)
        q=brackets(native_ref,target,1_250_000_000)
        assert q is not None, 'mark unsupported on the fixed original denominator'
        i,j=q
        native_mid=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((target-native_ref[i])/(native_ref[j]-native_ref[i]))
        targets.append(float((native_mid-origin)@u-length/2))
    assert len(targets)==len(orig)==31
    return np.asarray(targets)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('archive','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert digest(a.archive)==P03_SHA
    frozen=read(R/'F49_P03_support.json')['members']
    orig=data_windows(a.archive,'P03',frozen,31)
    actual=native_targets(a.archive,frozen,orig)
    labels=np.asarray([y for _,y in orig])
    delta=actual-labels
    ver=read(R/'F47_three_block_calibration.json')
    assert digest(R/'F47_three_block_calibration.json')==F47_SHA
    with (R/'F49_P03_grouped_scores.csv').open(newline='') as f:
        anchors={(int(r['seed']),r['architecture'],r['recipe'],r['sign'],r['arm']):r for r in csv.DictReader(f)}
    assert len(anchors)==48
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    lock=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={n:windows(setup(a.vienna,n),lock[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    fits=[]
    verified=0
    for h in ver['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        m=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(m)==h['state_sha256']
        predictions=batch_predict(m,orig,'full')
        reference_native=[(z,float(y)) for (z,_),y in zip(predictions,actual,strict=True)]
        assert all(z is x for (z,_),(x,_) in zip(predictions,reference_native,strict=True))
        for tag,pad in [('raw',0.),('s1',h['s1_pad_m']),('s1_p04',h['s1_p04_pad_m'])]:
            old=score(predictions,pad)
            new=score(reference_native,pad)
            changed_hits=0
            for (z,y),(_,u) in zip(predictions,reference_native,strict=True):
                for low,_,high in z.values():
                    changed_hits+=(low-pad<=y<=high+pad)!=(low-pad<=u<=high+pad)
            for side in ('earlier','later'):
                for mode in ('sync','shifted'):
                    if tag!='raw':
                        r=anchors[(*key,side,mode)]
                        assert int(r['windows'])==31
                        np.testing.assert_allclose(old[side][mode],[float(r[f'{tag}_{q}']) for q in
                             ('coverage','width_m','median_mae_m','interval_score_m')],atol=1e-8,rtol=0)
                        verified+=1
                    assert old[side][mode][1]==new[side][mode][1]
                x,y=old[side],new[side]
                fits.append(dict(seed=key[0],arch=key[1],recipe=key[2],pad=tag,side=side,
                    matched={'sync':x['sync'],'shifted':x['shifted'],'d':x['delta'],'P':x['cross_product_m2'],'joint_direction':x['raw_joint_directions']},
                    native={'sync':y['sync'],'shifted':y['shifted'],'d':y['delta'],'P':y['cross_product_m2'],'joint_direction':y['raw_joint_directions']},
                    membership_changes_all_offsets_both_signs=int(changed_hits)))
        print('verified frozen fit',*key,flush=True)
    assert verified==96 and len(fits)==72
    stats={}
    for tag in ('raw','s1','s1_p04'):
        rows=[z for z in fits if z['pad']==tag]
        def sign(x):return (x>1e-12)-(x< -1e-12)
        stats[tag]={
          'fit_side_pairs':len(rows),
          'membership_changes_across_fits':sum(z['membership_changes_all_offsets_both_signs'] for z in rows if z['side']=='earlier'),
          'delta_sign_changes_by_metric':{k:sum(sign(z['matched']['d'][i])!=sign(z['native']['d'][i]) for z in rows)
                     for i,k in enumerate(('coverage','interval_width','point_mae','interval_score'))},
          'joint_direction_matched_native':[sum(z[c]['joint_direction'] for z in rows) for c in ('matched','native')],
          'max_label_only_change_in_between_arm_difference':np.max(np.abs([
                   np.asarray(z['native']['d'])-z['matched']['d'] for z in rows]),axis=0).tolist()}
    out={'archive_sha256':P03_SHA,'windows':31,'verified_padded_groups':verified,
         'label_changes_m':{'mean_signed':float(np.mean(delta)),'mean_abs':float(np.mean(abs(delta))),'max_abs':float(max(abs(delta)))},
         'score_columns':['coverage_fraction','width_m','median_mae_m','interval_score_m'],
         'summary_by_pad':stats,'fit_side_rows':fits}
    a.out.write_text(json.dumps(out,allow_nan=False,separators=(',', ':'))+'\n')


if __name__=='__main__':
    main()
