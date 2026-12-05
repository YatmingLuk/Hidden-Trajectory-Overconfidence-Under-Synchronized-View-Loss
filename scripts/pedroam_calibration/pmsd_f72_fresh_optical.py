"""Separate reference selection from a frozen F70 scorer on a fresh time strip."""
import argparse,json
from hashlib import sha256
from pathlib import Path
from itertools import product
import numpy as np

from scripts.pedroam_calibration.pmsd_f70_optical_score import score_fixture,homography,invproj
from scripts.pedroam_calibration.pmsd_f71_reference_fusion import matrix,hull,area,intersect,limit


def derive(root,ann,reg):
    assert reg['input_views']==['C1','C3'] and reg['heldout_views']==['C4','C6']
    lock=dict(reg,heldout_view='C4',source_frames=list(range(*[reg['endpoints'][0],reg['endpoints'][1]+1,5])))
    at=reg['target']
    assert set(ann['rectangles']) in ({'C4','C6'},{'C6'})
    # F70 predictor unchanged. Its C4-only helper is bypassed for the
    # one-reference branch so an absent C4 creates no synthetic rectangle.
    s,e=reg['endpoints']
    base,tip=[np.mean([invproj(np.linalg.inv(homography(root,c)),ann[c][str(j)]) for c in reg['input_views']],axis=0) for j in (s,e)]
    d=tip-base
    u=d/np.linalg.norm(d); P=np.array([u,[-u[1],u[0]]])
    c=float(np.linalg.norm(d)); assert c>=2
    g={view:{int(j):invproj(np.linalg.inv(homography(root,view)),px) for j,px in ann[view].items() if px is not None} for view in reg['input_views']}
    assert all(at in v and {s,e}<=set(v) for v in g.values())
    a,b=(g[k] for k in reg['input_views'])
    q=dict(chord_m=c,input_A_along_m={j:float((x-base)@u) for j,x in a.items()},
           input_B_along_m={j:float((x-base)@u) for j,x in b.items()},lock=lock,
           matching_view_distances_m=[float(np.linalg.norm(a[j]-b[j])) for j in a.keys()&b.keys()])
    polygons={}
    for c,(x1,y1,x2,y2) in ann['rectangles'].items():
        K=np.linalg.inv(matrix(root,c))
        polygons[c]=hull(P@(invproj(K,px)-base) for px in product((x1,x2),(y1,y2)))
    targets={}
    outcomes={}
    for tol in (0.,.25):
        z={k:hull(p+off for p in ps for off in product((-tol,tol),repeat=2)) for k,ps in polygons.items()}
        overlap=intersect(z['C4'],z['C6']) if len(z)==2 else z['C6']
        head='reference_fusion' if len(z)==2 else 'C6_only'
        key=head+('_nominal' if tol==0 else '_plus_0p25m')
        outcome=dict(per_view_chord_m={c:limit(p,0) for c,p in z.items()},joint_chord_m=limit(overlap,0),joint_area_m2=area(overlap))
        outcomes[key]=outcome
        if outcome['joint_chord_m'] is not None:
            targets[key]=outcome['joint_chord_m']
    q['target_ranges_m']=targets
    return dict(scorer_fixture=q,reference_quality=outcomes)


def score(f):
    b=score_fixture(f['scorer_fixture'])
    b['reference_quality']=f['reference_quality']
    for c in f['reference_quality']:
        if c not in b['reference_and_scores']:
            b['reference_and_scores'][c]={'status':'geometric discordance; no joint score'}
    b['scope']='One fresh same-index WILDTRACK optical episode; C6 held out from the frozen F70 predictor. The ground-support label is conditional on published calibration.'
    return b


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('raw','annotations','registration','fixture','write-fixture'):
        p.add_argument('--'+k,type=Path)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    if a.fixture:
        f=json.loads(a.fixture.read_text())
    else:
        f=derive(a.raw,json.loads(a.annotations.read_text()),json.loads(a.registration.read_text()))
        if a.write_fixture:
            a.write_fixture.write_text(json.dumps(f,indent=2,allow_nan=False)+'\n')
    a.out.write_text(json.dumps(score(f),indent=2,allow_nan=False)+'\n')
