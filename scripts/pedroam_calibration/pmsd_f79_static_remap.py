"""Static-background screen for a simple Hannover view2 export transform."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
from scipy.optimize import differential_evolution

from scripts.pedroam_calibration.pmsd_f77_hannover_screen import archive,member
from scripts.pedroam_calibration.pmsd_f78_stereo_gate import calibration

VIEWS=(1,2,3)
FRAMES=(39,59,79,200,220,240)
HEIGHTS=(-1.83,-1.73,-1.93)
CAL_SHA='bbd5416610098a183cc6da9fc53c0b9e69ab3c3ccd99a6a1af9245f5c80e48b9'


def get_images(root):
    z={i:archive(root,i) for i in VIEWS}
    tasks=[(i,f'view{i}/0001/left/{k:06d}.png') for i in VIEWS for k in FRAMES]
    def get(job):
        i,key=job; m,n=z[i]; data=member(root,i,m[key],n)
        p=root/key
        with Image.open(p) as im:
            return i,key,sha256(data).hexdigest(),np.asarray(im.convert('L'))
    with ThreadPoolExecutor(max_workers=6) as e:
        rows=list(e.map(get,tasks))
    return ({i:np.median([a for j,_,_,a in rows if j==i],axis=0) for i in VIEWS},
            {k:h for _,k,h,_ in rows})


def evaluate(ims,cal,z):
    x,y=np.meshgrid(np.linspace(-1,16,171),np.linspace(17,0,171))
    xyz=np.stack([x,y,np.full_like(x,z)],axis=-1)
    def project(i):
        p,_,o,r,_=cal[i]
        xyh=((xyz-o)@r)@p[:,:3].T
        return xyh[...,:2]/xyh[...,2,None],xyh[...,2]
    def inside(uv,i):
        h,w=ims[i].shape
        return (uv[...,0]>2)&(uv[...,0]<w-3)&(uv[...,1]>2)&(uv[...,1]<h-3)
    def read(uv,i):
        return map_coordinates(ims[i],(uv[...,1],uv[...,0]),order=1,cval=0)
    u,d=project(2); a,ad=project(3); b,bd=project(1)
    ref={1:read(b,1),3:read(a,3)}
    ok=inside(a,3)&inside(b,1)&(ad>0)&(bd>0)&(d>0)
    train=ok&(x>=2.2)&(x<=6.2)&(y>=9.5)&(y<=12.6)
    hold=ok&(x>=2.0)&(x<=6.7)&(y>=6.1)&(y<=9.0)
    assert not np.any(train&hold) and min(train.sum(),hold.sum())>600
    regions={'fit_view3':(train,3),'heldout_view3':(hold,3),'heldout_view1':(hold,1)}
    # Cache spatial subsamples before numerical search.
    fitted={k:(u[m],ref[i][m]) for k,(m,i) in regions.items()}
    def stat(v,k):
        pixel,aa=fitted[k]
        uv=pixel*v[2:]+v[:2]
        visible=inside(uv,2); share=float(visible.mean())
        if share<.8: return None,share
        bb=read(uv,2)
        r=np.corrcoef(aa[visible],bb[visible])[0,1]
        return (float(r) if np.isfinite(r) else None),share
    def objective(v):
        r,s=stat(v,'fit_view3')
        return -(r if r is not None else -1)+.1*(1-s)
    tests={
        'archive_as_is':[0,0,1,1],
        'extent_ratio_only':[0,0,1521/1920,691/1200],
    }
    objectives={}
    for name,bounds in (
        ('translation',[(-250,140),(-500,-60),(1,1),(1,1)]),
        ('axis_scale_plus_translation',[(-350,230),(-500,30),(.6,1.3),(.45,1.3)])):
        fits=[differential_evolution(objective,bounds,seed=seed,popsize=12,tol=1e-7)
              for seed in (29,107,231)]
        opt=min(fits,key=lambda v:v.fun)
        tests[name]=opt.x.tolist()
        objectives[name]=[float(f.fun) for f in fits]
    return dict(fit_points=int(train.sum()),heldout_points=int(hold.sum()),
        view1_vs_view3_control={k:float(np.corrcoef(ref[1][m],ref[3][m])[0,1])
                              for k,m in (("fit",train),("heldout",hold))},optimizer_objectives=objectives,
        transforms={n:dict(translation_xy_px=v[:2],scale_xy=v[2:],
            **{k:dict(correlation=r,in_raster_fraction=s) for k in regions for r,s in [stat(v,k)]})
            for n,v in tests.items()})


def run(root):
    a=root/'calibration.zip'
    assert sha256(a.read_bytes()).hexdigest()==CAL_SHA
    cal={i:calibration(a,i) for i in VIEWS}
    ims,manifest=get_images(root)
    return dict(calibration_sha256=CAL_SHA,image_digest_by_member=manifest,
        fit_world_box_xy=[2.2,9.5,6.2,12.6],heldout_world_box_xy=[2.0,6.1,6.7,9.0],
        height_branches={str(z):evaluate(ims,cal,z) for z in HEIGHTS},
        scope='Static scene only. Photometric agreement tests are not geometric calibration certificates.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive-dir',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.archive_dir),indent=2,allow_nan=False)+'\n')
