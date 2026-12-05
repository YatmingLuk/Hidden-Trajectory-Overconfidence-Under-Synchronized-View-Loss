import ctypes as C
from PIL import Image
from pathlib import Path
import datetime
def bind(n,rt,*at):
 f=getattr(lib,n);f.restype=rt;f.argtypes=at;return f
lib=C.CDLL('libzbar.so.0');vp=C.c_void_p;ui=C.c_uint
mk=bind('zbar_image_scanner_create',vp);dest=bind('zbar_image_scanner_destroy',None,vp)
im=bind('zbar_image_create',vp);imdest=bind('zbar_image_destroy',None,vp)
fmt=bind('zbar_image_set_format',None,vp,C.c_ulong)
size=bind('zbar_image_set_size',None,vp,ui,ui)
data=bind('zbar_image_set_data',None,vp,vp,C.c_ulong,vp)
run=bind('zbar_scan_image',C.c_int,vp,vp)
first=bind('zbar_image_first_symbol',vp,vp)
nxt=bind('zbar_symbol_next',vp,vp); payload=bind('zbar_symbol_get_data',C.c_char_p,vp)
def read(p):
 sc=mk()
 try:
  for a in (p,p.resize((p.width*2,p.height*2),Image.Resampling.BICUBIC)):
   z=im();buf=C.create_string_buffer(a.tobytes());fmt(z,int.from_bytes(b'Y800','little'));size(z,*a.size)
   data(z,buf,len(a.tobytes()),None)
   try:
    if run(sc,z)>0:
     s=first(z)
     while s:
      try:
       t=float(payload(s));dt=datetime.datetime.fromtimestamp(t,datetime.timezone.utc)
       if 2020<=dt.year<=2030:return t
      except (TypeError,ValueError,OverflowError,OSError):pass
      s=nxt(s)
   finally:imdest(z)
 finally:dest(sc)

if __name__=='__main__':
    import sys
    root=Path(sys.argv[1])
    for p in sorted(root.glob('326-?.qr/*.png')):
        src=Image.open(p).convert('L')
        box=(1030,860,1280,1050) if p.parent.name=='326-1.qr' else (845,960,1130,1080)
        v=read(src.crop(box))
        if v is not None:
            print(p.parent.name,p.name,v)
