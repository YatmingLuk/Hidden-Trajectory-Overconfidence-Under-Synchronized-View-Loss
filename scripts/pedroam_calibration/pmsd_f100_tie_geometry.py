"""Explore the opposite centering tie on identical windows without changing deletion budgets."""
import argparse
import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import torch

from pmsd.design import Grid, budget, offsets, paired_score
from pmsd.tampere import NS, brackets, reference, xy
from .pmsd_f47_calibration_only import data_windows
from .pmsd_f48_fixed_holdouts import F47_SHA
from .pmsd_f56_campus_reveal import PANELS, R, panel, read, source
from .pmsd_f57_p03_reveal import BASE, P03_SHA, digest
from scripts.pmsd_native_sequence_pilot import EXPECTED, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_pedroam_calibration_support import phone, ref
from scripts.pmsd_real_neural_pilot import padded
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import actual_phone, device_panel, embed
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight


def windows_raw(dev,rt,rp,quality):
    g,_,a,*_=dev
    lo=max(g[0],a[0],rt[0])
    hi=min(g[-1],a[-1],rt[-1])
    anchor=lo if quality is None else rt[0]
    for st in range((int(anchor)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        if st<lo:
            continue
        t=st+12*NS
        br=brackets(rt,t,1_250_000_000)
        if br is None or (quality is not None and not all(quality[j,0]==1 for j in br)):
            continue
        i,j=br
        p=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((t-rt[i])/(rt[j]-rt[i]))
        grid=Grid(st,st+24*NS,NS)
        built,_=device_panel(dev,grid,p)
        if built:
            A,B,sh,W,u,y=built
            keys=sorted(i for i in sh if -i in sh)
            if keys:
                yield grid,A,B,sh,tuple(W),y,keys


def p03_windows(archive):
    frozen=read(R/'F49_P03_support.json')['members']
    orig=data_windows(archive,'P03',frozen,31)
    gn,=[k for k in frozen if '/gnsslogger/' in k]
    imu,=[k for k in frozen if '/sensorlogger/' in k]
    refpath,=[k for k in frozen if k.startswith('reference/P03/')]
    with zipfile.ZipFile(archive) as z:
        g,geo,a,acc,_=phone(z,gn,imu)
        r,geo_ref,_=ref(z,refpath)
    raw=list(windows_raw((g,xy(geo,geo_ref[0]),a,acc,0.),r,xy(geo_ref,geo_ref[0]),None))
    return orig,raw


def campus_windows(root):
    for name,((ph,ro),tag,n) in PANELS.items():
        orig,meta=panel(root,ph,ro)
        assert len(orig)==n and meta==read(R/f'{tag}_support.json')['panels'][name]
        r,pos,q=reference(root/ro)
        dev=actual_phone(root/ph,pos[0])
        yield name,(orig,list(windows_raw(dev,r,xy(pos,pos[0]),q)))


def design(orig,raw):
    rec=defaultdict(list)
    counts={k:Counter() for k in range(1,5)}
    assert len(orig)==len(raw)
    for (arms,truth),(grid,A,B,sh,w,y,keys) in zip(orig,raw,strict=True):
        w=tuple(sorted(w))
        assert truth==y and set(arms)=={0,*keys}
        assert len(w)==10 and w[0]==grid.q-5 and w[-1]==grid.q+4
        assert np.array_equal(arms[0],embed(grid,A,B,w,w)[:,:4])
        w1=tuple(x+1 for x in w)
        alt=offsets(grid,w1,{j:tuple(v) for j,v in B.items()})
        for k in (j for j in keys if j>0):
            c=counts[k]
            c['original']+=1
            if budget(A,w1)!=budget(A,w):
                c['A_center_budget_changed']+=1
            if budget(B,w1)!=budget(B,w):
                c['B_center_budget_changed']+=1
            if not all(j in alt for j in (-k,k)):
                c['alternative_mirror_unavailable']+=1
            if budget(A,w1)!=budget(A,w) or budget(B,w1)!=budget(B,w) or not all(j in alt for j in (-k,k)):
                continue
            vv0=[sh[-k],sh[k]]
            vv1=[alt[j][0] for j in (-k,k)]
            assert all(grid.q in x for x in (*vv0,*vv1,w,w1))
            def restored(W,V):
                return [j for j in sorted(set(W)-set(V)) if len(B[j])]
            r0=[restored(w,x) for x in vv0]
            r1=[restored(w1,x) for x in vv1]
            if set(map(len,r0+r1))!={k}:
                c['recovered_count_not_matched']+=1
                continue
            d0=[min(abs(j-grid.q) for j in x) for x in r0]
            d1=[min(abs(j-grid.q) for j in x) for x in r1]
            assert d0==[5-k,6-k] and d1==[6-k,5-k]
            original={j:embed(grid,A,B,w,m)[:,:4] for j,m in zip((0,-1,1),(w,*vv0))}
            assert all(np.array_equal(z,arms[j*k]) for j,z in original.items())
            alternative={j:embed(grid,A,B,w1,m)[:,:4] for j,m in zip((0,-1,1),(w1,*vv1))}
            fixedA={j:embed(grid,A,B,w,m)[:,:4] for j,m in zip((0,-1,1),(w1,*vv1))}
            assert all(np.array_equal(fixedA[j][:,[0,2]],original[j][:,[0,2]]) for j in fixedA)
            assert all(np.array_equal(fixedA[j][:,[1,3]],alternative[j][:,[1,3]]) for j in fixedA)
            rec[k].append((original,alternative,fixedA,y))
            c['paired']+=1
    return rec,{k:dict(c) for k,c in counts.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('archive','data','vienna','out'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--support-only',action='store_true')
    p.add_argument('--emit-fits',action='store_true',help='Include per-fit aggregate arm scores (F104).')
    a=p.parse_args()
    assert digest(a.archive)==P03_SHA
    checks=source(a.data,False)
    inputs={'p03':p03_windows(a.archive),**dict(campus_windows(a.data))}
    d={}
    supports={}
    for name,(old,raw) in inputs.items():
        d[name],supports[name]=design(old,raw)
        print(name,supports[name],flush=True)
    output={'tampere_members':checks,'p03_archive_sha256':P03_SHA,'support':supports,
        'branches':['original_tie','alternative_tie','alternative_B_only_fixed_A'],
        'arm_order':['centered_B','earlier_B','later_B'],'metrics':['coverage','width_m','mae_m','interval_score_m']}
    if a.support_only:
        a.out.write_text(json.dumps(output,allow_nan=False,indent=2)+'\n')
        return
    pad=R/'F47_three_block_calibration.json'
    assert digest(pad)==F47_SHA
    sparse={}
    assert preflight(a.vienna,sparse)==read(BASE/'results/pmsd_three_arm_fit.json')['source']
    info=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']['vienna_r16']['archived_support']
    src={n:windows(setup(a.vienna,n),info[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    plans={'continuous_only':training(src),'three_arm':fit_inputs(src,sparse)}
    fit=[]
    for h in read(pad)['results']:
        key=(h['seed'],h['architecture'],h['recipe'])
        m=model_fit(key[1],'full',key[0],*plans[key[2]])
        assert state_digest(m)==h['state_sha256']
        for n,c in d.items():
            for k,rr in c.items():
                for b,branch in enumerate(output['branches']):
                    scored=batch_predict(m,[(r[b],r[3]) for r in rr],'full')
                    for name,pd in [('raw',0.),('s1_p04',h['s1_p04_pad_m'])]:
                        arm=np.mean([[paired_score(padded(z[j],pd),y) for j in (0,-1,1)] for z,y in scored],axis=0)
                        fit.append([n,*key,k,branch,name,len(rr),arm.tolist()])
        print('verified frozen fit',*key,flush=True)
    groups=defaultdict(list)
    for row in fit:
        n,_,_,recipe,k,branch,padname,c,arm=row
        groups[n,recipe,k,branch,padname,c].append(arm)
    summary=[]
    for grp,val in groups.items():
        assert len(val)==6
        arr=np.mean(val,axis=0)
        summary.append([*grp,arr.tolist(),float(arr[1,2]-arr[2,2])])
    output.update(verified_model_states=12,
                  summary_columns=['panel','recipe','k_s','branch','pad','windows','arm_means','earlier_minus_later_mae_m'],
                  summary=summary)
    if a.emit_fits:
        output['fit_columns']=['walk','seed','arch','recipe','k_s','branch','pad','n','means']
        output['fit_rows']=fit
    a.out.write_text(json.dumps(output,allow_nan=False,separators=(',', ':'))+'\n')


if __name__=='__main__':
    main()
