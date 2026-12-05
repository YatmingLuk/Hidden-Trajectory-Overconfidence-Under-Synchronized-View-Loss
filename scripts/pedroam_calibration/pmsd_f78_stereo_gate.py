"""Recompute F78 fixed-landmark and shared-frame validation from pixel marks."""
import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path
import re
from zipfile import ZipFile
import numpy as np


def calibration(archive, view):
    with ZipFile(archive) as z:
        ext=z.read(f'calibration/view{view}/extrinsics.txt').decode()
        pose=z.read(f'calibration/view{view}/absolute.txt').decode()
    def matrix(k):
        m=re.search(rf'^P{k}:.*?data:\s*\[(.*?)\]',ext,re.S|re.M)
        return np.fromstring(m[1],sep=',').reshape(3,4)
    x=np.fromstring(re.search(r'^X0:\s*(.*)$',pose,re.M)[1],sep=' ')
    r=np.fromstring(re.search(r'^R:\s*(.*)$',pose,re.M)[1],sep=' ').reshape(3,3)
    assert np.allclose(r.T@r,np.eye(3),atol=2e-6) and np.linalg.det(r)>0
    roi=[int(re.search(rf'^ROI1{k}:\s*(\d+)',ext,re.M)[1]) for k in 'xywh']
    return matrix(1),matrix(2),x,r,roi


def triangulate(p,q,a,b):
    x,y=a;u,v=b
    A=np.array([x*p[2]-p[0],y*p[2]-p[1],u*q[2]-q[0],v*q[2]-q[1]])
    _,_,V=np.linalg.svd(A)
    return V[-1,:3]/V[-1,3]


def project(P,x):
    v=P@np.r_[x,1]
    return v[:2]/v[2],v[2]


def run(f, cal):
    archive_digest=sha256(cal.read_bytes()).hexdigest()
    assert archive_digest==f['calibration_sha256']
    cs={i:calibration(cal,i) for i in (1,2,3)}
    p,q,O,R,_=cs[3]
    summaries={}
    for i,sites in f['static_left_right_px'].items():
        l,r,*_=cs[int(i)]
        residual=[]; all_pos=True
        for a,b in sites:
            X=triangulate(l,r,a,b)
            all_pos &= bool(project(l,X)[1]>0 and project(r,X)[1]>0)
            residual.append(abs(a[1]-b[1]))
        summaries[i]=dict(n=len(sites),abs_row_residual_px=residual,all_positive_depth=all_pos)
    def project_world(C,i):
        l,_,o,r,_=cs[i]
        return project(l,r.T@(O+R@C-o))
    def in_rect(px,rect):
        x,y,u,v=rect; return bool(x<=px[0]<=u and y<=px[1]<=v)
    a,b=f['anonymized_shoe_pair_px']
    X=triangulate(p,q,a,b)
    data={}
    for i in (1,2):
        px,depth=project_world(X,i)
        w,h=f['image_size_px'][str(i)]
        rect=f['input_annotation_candidate_box_xyxy'][str(i)]
        data[str(i)]=dict(image_size_px=[w,h], archive_roi_xywh=cs[i][-1],
            archive_projection_px=list(px),positive_depth=bool(depth>0),
            in_decoded_image=bool(0<=px[0]<w and 0<=px[1]<h),
            in_candidate_bbox=in_rect(px,rect),vertical_delta_from_box_bottom_px=float(px[1]-rect[-1]))
    eps=f['pixel_stress_px']
    depths=[]
    for e in itertools.product((-eps,eps),repeat=4):
        Y=triangulate(p,q,np.array(a)+e[:2],np.array(b)+e[2:])
        depths.append(float(Y[2]))
    return dict(calibration_sha256=archive_digest,static=summaries,
        heldout_left_depth_m=float(X[2]),heldout_left_depth_box_corner_stress_m=[min(depths),max(depths)],
        heldout_row_disparity_px=a[1]-b[1], shared_frame_check=data,
        scope='Local stereo geometry and candidate-box correspondence audit; no midpoint score.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','calibration','output'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(json.loads(a.fixture.read_text()),a.calibration),indent=2,allow_nan=False)+'\n')
