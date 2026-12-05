"""Position-only native-phone interpolation against frozen P03 signed masks."""
import argparse
import csv
import json
from pathlib import Path
import zipfile

import numpy as np
import torch
from pmsd.design import Grid
from pmsd.tampere import NS, brackets, xy
from .pmsd_f47_calibration_only import data_windows
from .pmsd_f48_fixed_holdouts import F47_SHA
from .pmsd_f57_p03_reveal import BASE, R, P03_SHA, digest, read
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_pedroam_calibration_support import phone, ref, nearest
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import device_panel, embed
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight


def baselines(archive, frozen, orig):
    gn, = [k for k in frozen if '/gnsslogger/' in k]
    motion, = [k for k in frozen if '/sensorlogger/' in k]
    rpname, = [k for k in frozen if k.startswith('reference/P03/')]
    with zipfile.ZipFile(archive) as z:
        g, raw, a, acc, _ = phone(z,gn,motion)
        rt, rm, _ = ref(z,rpname)
    pe, rp = xy(raw,rm[0]), xy(rm,rm[0])
    dev = (g,pe,a,acc,0.)
    tmin = max(g[0],a[0],rt[0])
    tmax = min(g[-1],a[-1],rt[-1])
    baseline=[]
    distances=[]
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
        orig_arms,orig_y=orig[len(baseline)]
        assert y==orig_y and list(orig_arms)==[0,*ks]
        sync=orig_arms[0]
        assert np.array_equal(sync,embed(grid,A,B,w,w)[:,:4])
        q=grid.domain.index(grid.q)
        assert not sync[q,2]
        assert all(np.array_equal(arr[:,[0,2]],sync[:,[0,2]]) for arr in orig_arms.values())
        good=np.flatnonzero(sync[:,2])
        il=max(good[good<q])
        ir=min(good[good>q])
        cell_pred=(sync[il,0]*(ir-q)+sync[ir,0]*(q-il))/(ir-il)
        ep0,ep1=[nearest(g,t) for t in (grid.start_ns,grid.end_ns)]
        origin=pe[ep0]
        length=np.linalg.norm(pe[ep1]-origin)
        retained=[k for k in range(np.searchsorted(g,s),np.searchsorted(g,grid.end_ns))
                  if grid.index(g[k]) in grid.domain and grid.index(g[k]) not in w]
        il_raw=max(k for k in retained if g[k]<target)
        ir_raw=min(k for k in retained if g[k]>target)
        assert grid.index(g[il_raw])==grid.domain[il] and grid.index(g[ir_raw])==grid.domain[ir]
        wt=(target-g[il_raw])/(g[ir_raw]-g[il_raw])
        native_pred=((1-wt)*pe[il_raw]+wt*pe[ir_raw]-origin)@u-length/2
        baseline.append([abs(y),abs(cell_pred-y),abs(native_pred-y)])
        distances.append([(target-g[il_raw])/NS,(g[ir_raw]-target)/NS])
    assert len(baseline)==len(orig)==31
    return np.array(baseline),np.array(distances)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('archive','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert digest(a.archive)==P03_SHA
    frozen=read(R/'F49_P03_support.json')['members']
    orig=data_windows(a.archive,'P03',frozen,31)
    errors,bracket=baselines(a.archive,frozen,orig)
    names=['endpoints','retained_position_cell_centers','retained_position_native_times']
    direct=dict(zip(names,errors.mean(axis=0).tolist()))
    prior=read(R/'F93_p03_matched_flanks.json')
    assert abs(direct['endpoints']-prior['linear_mae_m']['endpoints'])<1e-12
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
        fixed={}
        for tag,k in [('s1','s1_pad_m'),('s1_p04','s1_p04_pad_m')]:
            sc=score(base,h[k])
            for sign in ('earlier','later'):
                for name in ('sync','shifted'):
                    z=anchors[(*key,sign,name)]
                    assert int(z['windows'])==31
                    np.testing.assert_allclose(sc[sign][name],[float(z[f'{tag}_{q}']) for q in ('coverage','width_m','median_mae_m','interval_score_m')],atol=1e-8,rtol=0)
                    nverify+=1
            fixed[tag]=sc
        arm={'sync':np.asarray([abs(z[0][1]-y) for z,y in base])}
        for name,side in [('earlier',-1),('later',1)]:
            arm[name]=np.asarray([np.mean([abs(q[1]-y) for k,q in z.items() if k*side>0]) for z,y in base])
        for name,z in arm.items():
            sc=fixed['s1']['later' if name=='later' else 'earlier']['sync' if name=='sync' else 'shifted']
            assert abs(float(z.mean())-sc[2])<1e-10
            fits.append({'seed':key[0],'arch':key[1],'recipe':key[2],'arm':name,
                         'point_mae_m':float(z.mean()),
                         'delta_vs_sync_m':float(np.mean(z-arm['sync'])),
                         'delta_vs_baselines_m':{k:float(np.mean(z-errors[:,i])) for i,k in enumerate(names)},
                         'paired_window_wins_vs_baselines':{k:int(np.count_nonzero(z<errors[:,i])) for i,k in enumerate(names)},
                         'archived_interval_groups':{k:v['later' if name=='later' else 'earlier']['sync' if name=='sync' else 'shifted'] for k,v in fixed.items()}})
        print('verified frozen fit',*key,flush=True)
    assert nverify==96 and len(fits)==36
    summary={}
    for recipe in plans:
        summary[recipe]={}
        for arm in ('sync','earlier','later'):
            rows=[x for x in fits if x['recipe']==recipe and x['arm']==arm]
            summary[recipe][arm]={k:float(np.mean([x[k] for x in rows])) for k in ('point_mae_m','delta_vs_sync_m')}
            summary[recipe][arm]['fits_beating_retained_native']=sum(x['delta_vs_baselines_m'][names[-1]]<0 for x in rows)
    result={'walks':1,'windows':31,'baseline_invariant_across_B_masks':True,'archive_sha256':P03_SHA,
            'phone_bracket_distance_seconds_min_median_max':np.quantile(bracket,[0,.5,1],axis=0).T.tolist(),
            'baselines_mae_m':direct,'verified_padded_groups':nverify,'neural_recipe_means':summary,'neural_fits':fits}
    a.out.write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
