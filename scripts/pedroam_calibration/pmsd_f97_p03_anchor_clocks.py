"""Compare the native and matched P03 reference clocks for fixed-anchor diagnostics."""
import argparse
import json
from pathlib import Path
import zipfile
import numpy as np

from pmsd.design import Grid
from pmsd.tampere import NS, brackets, xy
from .pmsd_f47_calibration_only import data_windows
from .pmsd_f57_p03_reveal import R, P03_SHA, digest, read, read_matches
from .pmsd_f96_tampere_anchor_attribution import describe, actual_ranks
from scripts.pmsd_pedroam_calibration_support import phone, ref, nearest
from scripts.pmsd_tampere_shared_support import device_panel, embed

def baselines(archive, frozen, orig):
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
    baseline=[]
    distances=[]
    diag={}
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
        for mode,tb,pred in [('retained',(g[il_raw],g[ir_raw]),native_pred),('endpoints',(s,grid.end_ns),0.)]:
            weights=(target-tb[0])/(tb[1]-tb[0])
            for clock,time in [('native_ref',native_ref),('matched_ref',rt)]:
                rr=[brackets(time,t,1_250_000_000) for t in tb]
                if any(x is None for x in rr):
                    continue
                anchor_xy=[rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((t-time[i])/(time[j]-time[i]))
                           for (i,j),t in zip(rr,tb,strict=True)]
                path=((1-weights)*anchor_xy[0]+weights*anchor_xy[1]-origin)@u-length/2
                diag.setdefault((mode,clock),{})[len(baseline)]=(path-y,pred-path,pred-y)
        baseline.append([abs(y),abs(cell_pred-y),abs(native_pred-y)])
        distances.append([(target-g[il_raw])/NS,(g[ir_raw]-target)/NS])
    assert len(baseline)==len(orig)==31
    return diag,np.array(baseline)



def one_comparison(m, ids):
    a,b=(m[k] for k in ('native_ref','matched_ref'))
    x,y=(np.asarray([d[i] for i in sorted(ids)]) for d in (a,b))
    np.testing.assert_allclose(x[:,2],y[:,2],atol=1e-12,rtol=0)
    np.testing.assert_allclose(x.sum(axis=1)-x[:,2],x[:,2],atol=1e-10,rtol=0)
    np.testing.assert_allclose(y.sum(axis=1)-y[:,2],y[:,2],atol=1e-10,rtol=0)
    gap=np.abs(x[:,:2]-y[:,:2])
    names=('reference_path','phone_anchor')
    return {'windows':len(ids),'native_ref':describe(a,ids),'matched_ref':describe(b,ids),
            'mean_abs_component_delta_m':dict(zip(names,gap.mean(axis=0).tolist())),
            'max_abs_component_delta_m':dict(zip(names,gap.max(axis=0).tolist())),
            'dominance_changed_windows':int(sum((abs(x[:,0])<abs(x[:,1]))!=(abs(y[:,0])<abs(y[:,1]))))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('f94',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert digest(a.archive)==P03_SHA
    frozen=read(R/'F49_P03_support.json')['members']
    orig=data_windows(a.archive,'P03',frozen,31)
    d,errors=baselines(a.archive,frozen,orig)
    f94=read(a.f94)['baselines_mae_m']
    np.testing.assert_allclose(errors.mean(axis=0),
         [f94[k] for k in ('endpoints','retained_position_cell_centers','retained_position_native_times')],atol=1e-12,rtol=0)
    arms=('endpoints','retained')
    clocks=('native_ref','matched_ref')
    all_common=set.intersection(*(set(d[m,c]) for m in arms for c in clocks))
    result={'archive_sha256':P03_SHA,'all_scored_windows':len(orig),'four_way_common_windows':len(all_common),
            'original_rank_all':actual_ranks(errors,set(range(31))),
            'original_rank_four_way_common':actual_ranks(errors,all_common),
            'original_rank_outside_common':actual_ranks(errors,set(range(31))-all_common)}
    for arm in arms:
        m={c:d[arm,c] for c in clocks}
        ii=set(m[clocks[0]])&set(m[clocks[1]])
        result[arm]={'arm_support':{c:len(m[c]) for c in clocks},'arm_common':one_comparison(m,ii),
                     'four_way_common':one_comparison(m,all_common)}
    a.out.write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
