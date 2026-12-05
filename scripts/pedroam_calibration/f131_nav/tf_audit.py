"""Check actual MCAP connector and mount transforms (no participant messages)."""
from mcap_ranges import *
from scipy.spatial.transform import Rotation
def tfs(raw):
 p=4
 def al(n):
  nonlocal p
  p+=(4-p)%n
 def u(n):
  nonlocal p
  al(n);v=int.from_bytes(raw[p:p+n],'little');p+=n;return v
 def s():
  nonlocal p
  n=u(4);v=raw[p:p+n-1].decode();p+=n;return v
 n=u(4);out=[]
 for _ in range(n):
  a,b=u(4),u(4); parent=s();child=s();al(8);v=struct.unpack_from('<7d',raw,p);p+=56
  out.append(dict(parent=parent,child=child,translation_m=list(v[:3]),rpy_degrees=Rotation.from_quat(v[3:]).as_euler('xyz',degrees=True).tolist()))
 return out
if __name__=='__main__':
 s=scan(46);con,ch,_,_,_=s.summary()
 out={}
 for op,b in records(s.chunk(ch[0])):
  if op!=5:continue
  key,_,_,_=struct.unpack_from('<HIQQ',b)
  k=con[key]['topic']
  if k.endswith('tf_static'):out[k]=tfs(b[22:])
 pathlib.Path('F131_tf.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
