"""One predetermined short depth-only payload and reference-provenance check."""
import argparse, io, json, re, tempfile
from hashlib import sha256
from pathlib import Path
import numpy as np
from PIL import Image
import py7zr
TARGET_MS=[(14*3600+57*60+s)*1000 for s in (1,7,13,19,25)]
rx=re.compile(r'/(Color|Depth)/(?:Color|Depth)_(\d+)_(\d+)_(\d+)_(\d+)\.png$')
def ms(match):
    _,h,m,s,d=match.groups()
    return (int(h)*3600+int(m)*60+int(s))*1000+int(d)
def run(archive):
    color={}; depth={}
    with py7zr.SevenZipFile(archive) as z:
        names=z.getnames()
        for n in names:
            q=rx.search(n)
            if q:(depth if q[1]=="Depth" else color)[ms(q)]=n
    good=sorted(set(color)&set(depth))
    selected=[min(good,key=lambda s:(abs(s-t),s)) for t in TARGET_MS]
    assert len(set(selected))==5 and max(abs(s-t) for s,t in zip(selected,TARGET_MS))<=24
    extra=[n for n in sorted(names) if re.search(r'calib|intrinsic|extrinsic|scale|survey|ground.?truth|trajectory|pose',n,re.I)]
    with tempfile.TemporaryDirectory() as d:
        with py7zr.SevenZipFile(archive) as z:z.extract(path=d,targets=[depth[s] for s in selected])
        stats=[]
        for s,q in zip(selected,TARGET_MS):
            b=(Path(d)/depth[s]).read_bytes()
            with Image.open(io.BytesIO(b)) as im:
                a=np.asarray(im);good=a!=0
                stats.append(dict(offset_from_query_s=(q-TARGET_MS[2])/1000,frame_delta_ms=s-q,
                        hash=sha256(b).hexdigest(),shape=list(a.shape),mode=im.mode,
                        nonzero_fraction=float(good.mean()),p10_p50_p90_native_units=np.quantile(a[good],[.1,.5,.9]).tolist()))
    return dict(scope="fixed final 24-second Scene 14 window; no pose estimated",
                depth_frames=stats,camera_reference_named_members=extra,
                source_position_or_imu_values_read=False,independent_target_certified=False)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive');p.add_argument('out');a=p.parse_args()
    data=run(a.archive);Path(a.out).write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
    print(data)
