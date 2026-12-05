"""Create a private onboard RGB contact sheet for track-support inspection."""
from native_preflight import *
from PIL import Image,ImageDraw
from pathlib import Path
import os
def run(rundir,out):
 here=os.getcwd();os.chdir(rundir);s=scan(46);con,ch,_,st,_=s.summary()
 st0=st['first'];lo=st0+5*10**9;hi=lo+24*10**9
 cc=[v for v in ch if v['start_ns']<hi and v['end_ns']>=lo]
 b,e=cc[0]['byte_start'],cc[-1]['byte_start']+cc[-1]['chunk_bytes']
 cut=[b]+list(range(b+16000000,e,16000000))+[e]
 buf=b''.join(s.get(a,z) for a,z in zip(cut,cut[1:]))
 a={}
 for q in cc:
  i=q['byte_start']-b
  for op,p in records(dec(buf[i:i+q['chunk_bytes']],q)):
   if op!=5:continue
   k,_,ts,_=struct.unpack_from('<HIQQ',p)
   if con[k]['topic']!='/robot/camera/color/image_raw':continue
   j=int(round((ts-st0)/1e9))
   if not 5<=j<=28 or abs(ts-st0-j*10**9)>.08e9:continue
   payload=p[22:];k0=payload.index(b'\xff\xd8\xff')
   err=abs(ts-st0-j*10**9)
   if j not in a or err<a[j][0]:a[j]=(err,payload[k0:])
 os.chdir(here)
 canvas=Image.new('RGB',(4*250,6*171),'white'); d=ImageDraw.Draw(canvas)
 for i,j in enumerate(range(5,29)):
  if j not in a:continue
  x=i%4*250;y=i//4*171
  img=Image.open(io.BytesIO(a[j][1])).convert('RGB');img.thumbnail((247,151));canvas.paste(img,(x,y))
  d.text((x+4,y+151),str(j)+'s',fill='black')
 canvas.save(out)
 print('decoded',len(a))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
