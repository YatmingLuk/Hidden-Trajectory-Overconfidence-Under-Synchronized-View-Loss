"""Decompose point errors using reference at the fixed interpolation anchors."""
import argparse
import json
from pathlib import Path
import numpy as np
from pmsd.design import Grid
from pmsd.tampere import NS, brackets, reference, xy
from .pmsd_f56_campus_reveal import PANELS, R, panel, read, source
from scripts.pmsd_tampere_shared_support import actual_phone, device_panel, embed, nearest

def comparisons(root,phone,rover,orig):
    r,pos,quality=reference(root/rover)
    dev=actual_phone(root/phone,pos[0])
    ref=xy(pos,pos[0])
    g,pe,*_=dev
    lo=max(r[0],g[0],dev[2][0])
    hi=min(r[-1],g[-1],dev[2][-1])
    errors=[]
    times=[]
    diagnostics=[]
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
        near_times=(int(g[i0]),int(g[i1]))
        for mode,ends in [('retained',near_times),('endpoints',(st,grid.end_ns))]:
            reference_points=[]
            for t in ends:
                b=brackets(r,t,1_250_000_000)
                if b is None or not all(quality[i,0]==1 for i in b):
                    break
                left,right=b
                refpoint=ref[left] if left==right else ref[left]+(ref[right]-ref[left])*((t-r[left])/(r[right]-r[left]))
                reference_points.append(refpoint)
            if len(reference_points)!=2:
                continue
            lam=(tm-ends[0])/(ends[1]-ends[0])
            what_ref=((1-lam)*reference_points[0]+lam*reference_points[1]-origin)@u-length/2
            what_phone=native if mode=='retained' else 0.
            path=float(what_ref-y)
            anchor=float(what_phone-what_ref)
            signed=float(what_phone-y)
            assert abs(path+anchor-signed)<1e-10
            diagnostics.append((len(errors),mode,path,anchor,signed))
        errors.append([abs(y),abs(cell-y),abs(native-y)])
        times.append([(tm-g[i0])/NS,(g[i1]-tm)/NS])
    assert len(errors)==len(orig)
    return diagnostics, np.asarray(errors)



def describe(rows, indices):
    if not indices:
        return None
    a=np.asarray([rows[i] for i in sorted(indices)])
    path,anchor,total=a.T
    components=np.array([np.mean(path**2),np.mean(anchor**2),2*np.mean(path*anchor)])
    assert abs(sum(components)-np.mean(total**2))<1e-9
    return {'windows':len(indices),
        'mean_abs_m':dict(zip(('reference_path','phone_anchor','result'),np.mean(abs(a),axis=0).tolist())),
        'mean_signed_m':dict(zip(('reference_path','phone_anchor','result'),np.mean(a,axis=0).tolist())),
        'anchor_abs_larger':int(np.count_nonzero(abs(anchor)>abs(path))),
        'mse_components_m2':dict(zip(('reference_path_sq','phone_anchor_sq','twice_cross_term'),components.tolist())),
        'paired_absolute_component_min_max_m':dict(zip(('reference_path','phone_anchor','result'),
             np.stack([abs(a).min(axis=0),abs(a).max(axis=0)],axis=1).tolist()))}


def actual_ranks(errors,ids):
    if not ids:
        return None
    sel=errors[sorted(ids)]
    return {'windows':len(ids), 'endpoint_mae_m':float(sel[:,0].mean()), 'retained_mae_m':float(sel[:,2].mean()),
            'retained_wins':int(sum(sel[:,2]<sel[:,0]))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('f95',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    checks=source(args.data,False)
    f95=read(args.f95)
    result={}
    for name,((phone,rover),tag,n) in PANELS.items():
        old,meta=panel(args.data,phone,rover)
        assert len(old)==n and meta==read(R/f'{tag}_support.json')['panels'][name]
        found,errors=comparisons(args.data,phone,rover,old)
        np.testing.assert_allclose(errors.mean(axis=0),[f95['controls'][name]['mae_m'][k] for k in
             ('endpoints','retained_position_cell_centers','retained_position_native_times')],atol=1e-12,rtol=0)
        modes=('retained','endpoints')
        m={tag:{z[0]:z[2:] for z in found if z[1]==tag} for tag in modes}
        both=set.intersection(*(set(v) for v in m.values()))
        all_ids=set(range(n))
        result[name]={
          'all_scored_windows':n,
          'support':{**{k:len(m[k]) for k in modes},'common':len(both)},
          'component_diagnostics_on_each_support':{k:describe(m[k],set(m[k])) for k in modes},
          'component_diagnostics_on_common_support':{k:describe(m[k],both) for k in modes},
          'original_actual_ranks':{k:actual_ranks(errors,ids) for k,ids in {
             'all':all_ids,'retained_has_reference':set(m['retained']),
             'retained_lacks_reference':all_ids-set(m['retained']),
             'both_have_reference':both,'both_not_supported':all_ids-both}.items()}
        }
        print(name,result[name]['support'],result[name]['original_actual_ranks'],flush=True)
    args.out.write_text(json.dumps({'archive_checks':checks,'panels':result},allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
