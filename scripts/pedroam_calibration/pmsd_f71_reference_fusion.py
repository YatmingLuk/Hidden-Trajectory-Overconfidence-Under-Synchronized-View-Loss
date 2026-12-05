"""Fuse held-out optical ground-support polygons, retaining F70 predictions."""
import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scripts.pedroam_calibration.pmsd_f70_optical_score import invproj,homography,score_fixture,summarize

BASE=Path(__file__).resolve().parents[2]
R=BASE/'results/pedroam_calibration'


def matrix(root,c):
    if c=='C4':
        return homography(root,c)
    tag={'C6':'IDIAP2','C7':'IDIAP3'}[c]
    cal=root/'calibrations'
    nodes=ET.parse(cal/'intrinsic_zero'/f'intr_{tag}.xml')
    K=np.fromstring(nodes.find('camera_matrix/data').text,sep=' ').reshape(3,3)
    assert not np.fromstring(nodes.find('distortion_coefficients/data').text,sep=' ').any()
    ex=ET.parse(cal/'extrinsic'/f'extr_{tag}.xml')
    t=np.fromstring(ex.find('tvec').text,sep=' ')
    r=np.fromstring(ex.find('rvec').text,sep=' ')
    a=float(np.linalg.norm(r));x,y,z=r/a
    S=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
    O=np.eye(3)+np.sin(a)*S+(1-np.cos(a))*S@S
    assert np.allclose(O.T@O,np.eye(3)) and np.isclose(np.linalg.det(O),1)
    return K@np.column_stack((100*O[:,:2],t))


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def hull(points):
    p=sorted(set(tuple(map(float,x)) for x in points))
    def h(z):
        r=[]
        for q in map(np.array,z):
            while len(r)>1 and cross(r[-1]-r[-2],q-r[-1])<=0:
                r.pop()
            r.append(q)
        return r
    return h(p)[:-1]+h(reversed(p))[:-1]


def intersect(p,q):
    # Convex CCW clipping; closed boundaries retained.
    for a,b in zip(q,q[1:]+q[:1]):
        src,p=p,[]
        if not src:
            break
        g=lambda x:cross(b-a,x-a)
        for s,t in zip(src[-1:]+src[:-1],src):
            u,v=g(s),g(t)
            if (u>=0)!=(v>=0):
                p.append(s+u/(u-v)*(t-s))
            if v>=0:
                p.append(t)
    return p


def limit(p,k):
    v=[float(t[k]) for t in p]
    return [min(v),max(v)] if v else None


def area(p):
    return abs(sum(cross(a,b) for a,b in zip(p,p[1:]+p[:1])))/2 if p else 0.


def to_chord(root,local_ann,old):
    # Recreate F70's coordinate frame from the exact earlier endpoint pixels;
    # the released input-derived configuration has only chord-relative axes.
    s,e=old['lock']['endpoints']
    v=[[invproj(np.linalg.inv(homography(root,c)),local_ann[c][str(j)]) for c in ('C1','C3')] for j in (s,e)]
    left,right=map(lambda z:np.mean(z,axis=0),v)
    d=right-left;c=float(np.linalg.norm(d));assert abs(c-old['chord_m'])<1e-10
    u=d/c
    return left,np.array([u,[-u[1],u[0]]])


def derive(root,local_ann,ref,old):
    origin,O=to_chord(root,local_ann,old)
    Z={}
    assert ref['target_frame']==old['lock']['target']
    for camera,r in ref['primary'].items():
        x1,y1,x2,y2=r
        K=np.linalg.inv(matrix(root,camera))
        projected=[invproj(K,p) for p in itertools.product((x1,x2),(y1,y2))]
        Z[camera]=[list(q) for q in hull(O@(x-origin) for x in projected)]
    assert np.allclose(limit([np.array(z) for z in Z['C4']],0),old['target_ranges_m']['nominal_foot_support'])
    return dict(projected_reference_polygons_m=Z, status_by_candidate=ref['outcome_blind_status'],input_f70_fixture_sha256=sha256((R/'F70_optical_fixture.json').read_bytes()).hexdigest())


def evaluate(derived,old):
    oldscore=score_fixture(old)
    assert oldscore==json.loads((R/'F70_optical_scores.json').read_text())
    p=derived['projected_reference_polygons_m']
    triplet=lambda d: tuple(d[k] for k in ('lower_m','median_m','upper_m'))
    ss=triplet(oldscore['arms']['0'])
    ab={k:triplet(v) for k,v in oldscore['arms'].items() if k!='0'}
    todo={}
    for tol in (0.,.25):
        dd={c:hull(np.asarray(x)+d for x in v for d in itertools.product((-tol,tol),repeat=2)) for c,v in p.items()}
        z=dd['C4']
        for c,v in dd.items():
            if c!='C4':
                z=intersect(z,v)
        b=limit(z,0)
        a0=limit(dd['C4'],0)
        todo[str(tol)]=dict(per_camera_chord_bounds={k:limit(v,0) for k,v in dd.items()},
                           intersection_chord_m=b, original_C4_width_m=a0[1]-a0[0],
                           intersection_width_m=None if b is None else b[1]-b[0],
                           per_camera_ground_area_m2={k:area(v) for k,v in dd.items()},
                           intersection_area_m2=area(z),
                           sync_minus_shifted_bounds=None if b is None else {k:summarize(ss,v,*b) for k,v in ab.items()})
    return dict(scope="One same-index optical midpoint; independent image pixels, shared published calibration. No change to F70 input, predictions or mask budget.",
                camera_status=derived['status_by_candidate'], absolute_error_tie_locations_m={k:(ss[1]+v[1])/2 for k,v in ab.items()},
                results=todo)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('raw','pixels','new-reference','fixture','write-fixture'):
        ap.add_argument('--'+k,type=Path)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    p=R/'F70_optical_fixture.json';old=json.loads(p.read_text())
    if a.fixture:
        d=json.loads(a.fixture.read_text())
    else:
        d=derive(a.raw,json.loads(a.pixels.read_text()),json.loads(a.new_reference.read_text()),old)
        if a.write_fixture:
            a.write_fixture.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    assert d['input_f70_fixture_sha256']==sha256(p.read_bytes()).hexdigest()
    a.out.write_text(json.dumps(evaluate(d,old),indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
