"""Extract anonymous structural clouds and robot TF; no participant topics read."""
import sys
from pathlib import Path
from bisect import bisect_left
import numpy as np
from native_preflight import *
from floor import xyz
from scipy.spatial.transform import Rotation,Slerp

def decode_tf(raw):
 p=4
 def al(n):
  nonlocal p
  p+=(4-p)%n
 def u(n):
  nonlocal p
  al(n); v=int.from_bytes(raw[p:p+n],'little'); p+=n; return v
 def s():
  nonlocal p
  n=u(4);v=raw[p:p+n-1].decode();p+=n;return v
 n=u(4); out=[]
 for _ in range(n):
  t=u(4)*10**9+u(4); pa,cl=s(),s(); al(8)
  v=struct.unpack_from('<7d',raw,p);p+=56
  out.append((pa,cl,t,v))
 return out
def vox(x,size=.10):
 keys=np.floor(x/size).astype(np.int32)
 _,i=np.unique(keys,axis=0,return_index=True)
 return x[i]
def run(rundir,out):
 import os
 here=os.getcwd(); os.chdir(rundir)
 s=scan(46);con,ch,_,st,_=s.summary()
 first=st['first'];lo=first+5*10**9;hi=lo+24*10**9
 wanted=[q for q in ch if q['start_ns']<hi and q['end_ns']>=lo]
 start=wanted[0]['byte_start'];end=wanted[-1]['byte_start']+wanted[-1]['chunk_bytes']
 cuts=[start]+list(range(start+16000000,end,16000000))+[end]
 buf=b''.join(s.get(a,b) for a,b in zip(cuts,cuts[1:]))
 tf={}; grs={}; rob={}
 # 1 Hz samples, away from range edges; choose first at each sensor/slot.
 goals=first+np.arange(6,29)*10**9
 for q in wanted:
  i=q['byte_start']-start
  for op,b in records(dec(buf[i:i+q['chunk_bytes']],q)):
   if op!=5:continue
   k,seq,ts,pub=struct.unpack_from('<HIQQ',b);topic=con[k]['topic']
   if topic=='/robot/tf':
    for pa,cl,t,v in decode_tf(b[22:]):
     if 'wheel' in cl or t==0:continue
     key=(pa,cl); tf.setdefault(key,{})[t]=v
   if topic in ('/robot/rslidar_points','/grs/rslidar_points'):
    grp=rob if topic.startswith('/robot') else grs
    j=int(np.argmin(abs(goals-ts)))
    if abs(goals[j]-ts)<=0.10e9:
     raw,fr=cdr(b[22:]);prev=grp.get(j)
     if prev and (prev[0]==raw or abs(prev[1]-goals[j])<=abs(ts-goals[j])):continue
     x,_=xyz(b[22:]);x=x[np.isfinite(x).all(axis=1)]
     x=x[(np.linalg.norm(x[:,:2],axis=1)>.7)&(np.linalg.norm(x[:,:2],axis=1)<18)]
     grp[j]=[raw,ts,vox(x),fr]
 os.chdir(here)
 dat={};meta={}
 for key,v in tf.items():
  print(key,len(v),flush=True)
  if len(v)==0:continue
  a=sorted(v); rr=np.array([v[t] for t in a]);name='tf'+str(len(meta))
  dat[name+'_ns']=np.array(a,dtype=np.int64);dat[name]=rr;meta[name]=key
 for k,grp in [('grs',grs),('robot',rob)]:
  for j,(raw,log,x,fr) in grp.items():
   dat[k+str(j)]=x
   dat[k+str(j)+'_time']=np.array([raw,log],dtype=np.int64)
  print(k,len(grp),sorted(grp),{z[3] for z in grp.values()},flush=True)
 dat['metadata']=np.array(json.dumps(meta))
 np.savez_compressed(out,**dat)
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
