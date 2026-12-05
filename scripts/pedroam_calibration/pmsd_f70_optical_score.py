"""F70 single optical paired check with a held-out-camera target set."""
import argparse
import itertools
import json
from pathlib import Path
from statistics import mean
import xml.etree.ElementTree as ET

import numpy as np
from pmsd.design import paired_score, ref_coverage_delta


def vec(p,key):
    n=ET.parse(p).find(key)
    return np.fromstring(n.find('data').text if len(n) else n.text,sep=' ')


def homography(root,c):
    p=root/'calibrations'
    tag={'C1':'CVLab1','C3':'CVLab3','C4':'CVLab4'}[c]
    f=p/'intrinsic_zero'/f'intr_{tag}.xml'
    g=p/'extrinsic'/f'extr_{tag}.xml'
    K=vec(f,'camera_matrix').reshape(3,3)
    assert not vec(f,'distortion_coefficients').any()
    t=vec(g,'tvec')
    r=vec(g,'rvec')
    a=float(np.linalg.norm(r));x,y,z=r/a
    S=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
    R=np.eye(3)+np.sin(a)*S+(1-np.cos(a))*S@S
    assert np.allclose(R.T@R,np.eye(3)) and abs(np.linalg.det(R)-1)<1e-8
    # Extrinsics use centimeters; both output world axes use meters.
    return K@np.column_stack((100*R[:,:2],t))


def invproj(H,p):
    v=H@np.r_[p,1]
    assert v[2]>0
    return v[:2]/v[2]


def interpolate(col,removed,at):
    used={j:y for j,y in col.items() if j not in removed}
    l=max(t for t in used if t<at); r=min(t for t in used if t>at)
    return used[l]+(used[r]-used[l])*(at-l)/(r-l),[l,r]


def summarize(p,q,lo,hi):
    cov=ref_coverage_delta(p,q,lo,hi)
    # Differences in absolute error and proper interval score are piecewise
    # linear; possible breakpoints are both medians and interval endpoints.
    points={lo,hi,*[v for v in [*p,*q] if lo<=v<=hi]}
    d=np.array([np.array(paired_score(p,y))-paired_score(q,y) for y in points])
    return dict(coverage_delta_range=list(cov),width_delta_m=float(d[0,1]),
                median_error_delta_range_m=[float(d[:,2].min()),float(d[:,2].max())],
                interval_score_delta_range_m=[float(d[:,3].min()),float(d[:,3].max())])


def evaluate(root,pixels,lock):
    assert lock['input_views']==['C1','C3'] and lock['heldout_view']=='C4'
    inv={c:np.linalg.inv(homography(root,c)) for c in (*lock['input_views'],'C4')}
    s,e=lock['endpoints'];at=lock['target']
    assert 2*at==s+e
    a,b=[{int(j):invproj(inv[c],p) for j,p in pixels[c].items() if p is not None} for c in ('C1','C3')]
    assert set(a)|set(b)==set(lock['source_frames'])
    origin=(a[s]+b[s])/2
    end=(a[e]+b[e])/2
    chord=end-origin;c=float(np.linalg.norm(chord))
    assert c>=2
    u=chord/c
    along=lambda xy:float((xy-origin)@u)
    aa={j:along(p) for j,p in a.items()}
    bb={j:along(p) for j,p in b.items()}
    ci={int(j):[along(invproj(inv['C4'],point)) for point in itertools.product((x1,x2),(y1,y2))]
        for j,(x1,y1,x2,y2) in pixels['C4_reference_rectangles'].items()}
    bounds={
        'nominal_foot_support':(min(ci[at]),max(ci[at])),
        'plus_0p25m_reference_sensitivity':(min(ci[at])-.25,max(ci[at])+.25),
        'adjacent_index_envelope_sensitivity':(min(map(min,ci.values())),max(map(max,ci.values())))}
    distances=[float(np.linalg.norm(a[j]-b[j])) for j in a.keys()&b.keys()]
    fixture=dict(chord_m=c,input_A_along_m=aa,input_B_along_m=bb,lock=lock,
                 target_ranges_m=bounds,matching_view_distances_m=distances)
    return fixture


def score_fixture(q):
    lock=q['lock']; c=q['chord_m']; at=lock['target']; s,e=lock['endpoints']
    aa={int(k):v for k,v in q['input_A_along_m'].items()}
    bb={int(k):v for k,v in q['input_B_along_m'].items()}
    bounds=q['target_ranges_m']; distances=q['matching_view_distances_m']
    W=set(lock['sync_hide']); half=lock['half_width_m']
    an,ap=interpolate(aa,W,at)
    p={}
    for k in (0,*lock['signed_index_shifts']):
        V={j+5*k for j in W}
        assert at in W&V and {s,e}.isdisjoint(W|V)
        assert len(V&set(bb))==len(W&set(bb))
        if k:
            assert (W-V)&set(bb) and (V-W)&set(bb)
        bn,bp=interpolate(bb,V,at)
        x=mean((an,bn))
        p[str(k)]=dict(budget_records_and_cells={'A':[len(W&set(aa))]*2,'B':[len(V&set(bb))]*2},
                       A_used=ap,B_used=bp,lower_m=x-half,median_m=x,upper_m=x+half)
    # Endpoint-only prediction, context and query are shared across arms;
    # its interval and scores are therefore invariant for each fixed target.
    ep=(c/2-half,c/2,c/2+half)
    assert all(summarize(ep,ep,0,c)[f]==[0.,0.] for f in
               ('coverage_delta_range','median_error_delta_range_m','interval_score_delta_range_m'))
    triplet=lambda d:tuple(d[k] for k in ('lower_m','median_m','upper_m'))
    comp={}
    for name,(l,h) in bounds.items():
        comp[name]=dict(target_range_m=[l,h],sync_minus_offset={k:summarize(triplet(p['0']),triplet(v),l,h) for k,v in p.items() if k!='0'})
    for name,(l,h) in bounds.items():
        comp[name]['arm_minus_endpoint']= {k:summarize(triplet(v),ep,l,h) for k,v in p.items()}
    assert p['0']['B_used']==interpolate(bb,W,at)[1]
    return dict(walks=1,common_chord_m=c,matching_view_distance_min_max_m=[min(distances),max(distances)],
                endpoint_only_median_m=c/2,inputs_observed_frames={'A':sorted(aa),'B':sorted(bb)},
                arms=p,checks={'reset':'k=0 builds the synchronized mask and prediction','endpoint_invariance':True},
                reference_and_scores=comp,
                scope="One WILDTRACK optical walking segment, released capture-index synchronization; C4 observation-based label bounds conditional on released ground-plane calibration.",
                sensitivities="0.25 m and adjacent-frame envelope are declared stress cases, not validated error bounds.")

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('raw','pixels','lock','fixture','write-fixture'):
        p.add_argument('--'+k,type=Path)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.fixture:
        assert not any((a.raw,a.pixels,a.lock,a.write_fixture))
        q=json.loads(a.fixture.read_text())
    else:
        q=evaluate(a.raw,json.loads(a.pixels.read_text()),json.loads(a.lock.read_text()))
        if a.write_fixture:
            a.write_fixture.write_text(json.dumps(q,indent=2,allow_nan=False)+'\n')
    a.out.write_text(json.dumps(score_fixture(q),indent=2,allow_nan=False)+'\n')
