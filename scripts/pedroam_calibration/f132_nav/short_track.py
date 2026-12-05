"""Pick distinct native clouds and matched onboard RGB, independent of GRS annotations."""
from native_preflight import *
from floor import xyz
from PIL import Image,ImageDraw
from scipy.spatial.transform import Rotation
import os,numpy as np
from pathlib import Path
def camcal(b):
 p=4
 def al(n):
  nonlocal p
  p+=(4-p)%n
 def u(n):
  nonlocal p
  al(n); v=int.from_bytes(b[p:p+n],'little');p+=n;return v
 def s():
  nonlocal p
  n=u(4);v=b[p:p+n-1].decode();p+=n;return v
 sec,ns=u(4),u(4);f=s();h,w=u(4),u(4);model=s();n=u(4)
 al(8);d=struct.unpack_from('<'+str(n)+'d',b,p);p+=8*n; k=struct.unpack_from('<9d',b,p)
 return dict(size=[w,h],model=model,d=list(d),k=np.reshape(k,(3,3)).tolist())
def run(indir,ou):
 here=os.getcwd();os.chdir(indir);s=scan(46);con,ch,_,st,_=s.summary();ref=st['first']
 lo=ref+5*10**9;hi=lo+24*10**9
 pick=[x for x in ch if x['start_ns']<hi and x['end_ns']>=lo]
 start=pick[0]['byte_start'];end=pick[-1]['byte_start']+pick[-1]['chunk_bytes'];cuts=[start]+list(range(start+16000000,end,16000000))+[end]
 buf=b''.join(s.get(p,q) for p,q in zip(cuts,cuts[1:]))
 data={}; pics=[];camera=None
 for v in pick:
  if not(v['start_ns']<ref+int(7.5e9) and v['end_ns']>=ref+int(6.3e9)):continue
  i=v['byte_start']-start
  for op,m in records(dec(buf[i:i+v['chunk_bytes']],v)):
   if op!=5:continue
   ch,_,log,_=struct.unpack_from('<HIQQ',m);topic=con[ch]['topic'];b=m[22:]
   if topic=='/robot/rslidar_points':
    t,_=cdr(b);data.setdefault(t,(log,b))
   if topic=='/robot/camera/color/image_raw':
    t,_=cdr(b);pics.append((t,b))
   if topic=='/robot/camera/color/camera_info':camera=camcal(b)
 assert camera is not None
 os.chdir(here)
 canvas=Image.new('RGB',(3*320,4*263),'white');dr=ImageDraw.Draw(canvas)
 keys={}; private={}
 for i,(t,(log,b)) in enumerate(sorted(data.items())[:12]):
  t2,jpg=min(pics,key=lambda a:abs(a[0]-t)); im=Image.open(io.BytesIO(jpg[jpg.index(b'\xff\xd8\xff'):])).convert('RGB');im=im.resize((320,240))
  x=i%3*320;y=i//3*263;canvas.paste(im,(x,y));dr.text((x+2,y+241),f'{i}: {(log-ref)/1e9:.2f}s',fill='black')
  z,_=xyz(b);private[str(i)]=z; keys[str(i)]=dict(native_ns=t,relative_log_s=(log-ref)/1e9,camera_minus_lidar_ms=(t2-t)/1e6)
 canvas.save(ou+'.jpg');np.savez_compressed(ou+'.npz',**private)
 Path(ou+'.json').write_text(json.dumps(dict(camera=camera,scan=keys),indent=2)+'\n')
 print(camera,len(keys))
if __name__=='__main__':run(*sys.argv[1:])
