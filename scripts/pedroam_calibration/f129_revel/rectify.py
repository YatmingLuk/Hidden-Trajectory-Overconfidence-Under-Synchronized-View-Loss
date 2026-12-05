"""Verify author label coordinates with timestamp-identical raw/exported RGB."""
from anchors import *
from preflight import sess
from PIL import Image
from scipy.ndimage import map_coordinates
def run(sidecars,center,bag_name):
 con,stream,*_=sess(center,bag_name,[(i-1,i+1) for i in (-12,-4,4,12)])
 k= yaml_array(Path(sidecars)/'revel-calibration.yaml','K',3)
 d= yaml_array(Path(sidecars)/'revel-calibration.yaml','distortion',1)
 out=[]
 with zipfile.ZipFile(Path(sidecars)/'images.zip') as z:
  files={Path(n).stem:n for n in z.namelist() if Path(n).stem.isdigit()}
  frame=0
  for h,data in records(stream):
   if h[b'op']!=b'\x05':continue
   for q,v in records(io.BytesIO(data)):
    if q[b'op']!=b'\x02' or con[u32(q[b'conn'])][0]!='/dvs/image_raw':continue
    frame+=1
    if frame not in (20,55,90,125,160):continue
    t=ros_time(v,4)
    if str(t) not in files:continue
    off=16+u32(v,12);hh,ww,nn=struct.unpack_from('<III',v,off);off+=12
    enc=v[off:off+nn].decode();off+=nn
    endian,step,len0=struct.unpack_from('<BII',v,off);off+=9
    raw=np.frombuffer(v,dtype=np.uint8,count=len0,offset=off).reshape(hh,step)
    if enc in ('bgr8','rgb8'):raw=raw[:,:ww*3].reshape(hh,ww,3).mean(axis=2)
    else: assert enc=='mono8',enc
    raw=np.asarray(raw,float)
    img=np.asarray(Image.open(io.BytesIO(z.read(files[str(t)]))).convert('RGB'),float).mean(axis=2)
    assert img.shape==(hh,ww)
    yy,xx=np.mgrid[12:hh-12:2,12:ww-12:2]
    xy=np.column_stack([xx.ravel(),yy.ravel()])
    norm=(xy-k[:2,2])/np.diag(k)[:2]
    ss=np.sum(norm**2,axis=1)
    u,v0=norm.T
    tang=np.stack([2*d[2]*u*v0+d[3]*(ss+2*u*u),d[2]*(ss+2*v0*v0)+2*d[3]*u*v0],axis=-1)
    distorted=(norm*(1+d[0]*ss+d[1]*ss*ss)[:,None]+tang)*np.diag(k)[:2]+k[:2,2]
    und=map_coordinates(raw,distorted[:,::-1].T,order=1)
    target=img[yy,xx].ravel()
    out.append({'frame_ordinal':frame,'raw_encoding':enc,'width':ww,'height':hh,'mae_same_pixels':float(np.mean(abs(raw[yy,xx].ravel()-target))),'mae_pinhole_K_undistort':float(np.mean(abs(und-target)))})
 return {'image_pairs':out}
if __name__=='__main__':
 a=run(sys.argv[1],float(sys.argv[2]),sys.argv[3]);Path(f'{sys.argv[3]}_rectify.json').write_text(json.dumps(a,indent=2)+'\n');print(a)
