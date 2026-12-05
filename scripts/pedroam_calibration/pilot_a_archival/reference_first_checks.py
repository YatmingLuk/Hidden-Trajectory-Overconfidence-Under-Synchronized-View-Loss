"""Reference-first checks for public releases. No smartphone data, reference coordinates or outcomes are printed."""
import sys

def ege():
    import ctypes as c, json, os, pathlib, struct, zlib
    head=pathlib.Path('ege_start.bin').read_bytes(); tail=pathlib.Path('ege_end.bin').read_bytes()
    size=676484294; tail_start=size-len(tail)
    assert len(head)==32 and head[:6]==b"7z\xbc\xaf\x27\x1c"
    hcrc,off,ln,ncrc=struct.unpack_from('<IQQI',head,8)
    assert (zlib.crc32(head[12:])&0xffffffff)==hcrc
    assert tail_start<=32+off<=size-ln
    assert (zlib.crc32(tail[32+off-tail_start:32+off-tail_start+ln])&0xffffffff)==ncrc
    with open('metadata_only_sparse.7z','wb') as f:
     f.write(head); f.seek(tail_start);f.write(tail)
    assert os.stat('metadata_only_sparse.7z').st_size==size
    lib=c.CDLL('libarchive.so.13')
    def f(n,r,*a):
     o=getattr(lib,n);o.restype=r;o.argtypes=list(a);return o
    ptr=c.c_void_p; st=c.c_char_p; i=c.c_int; n=c.c_size_t
    P=f('archive_read_new',ptr)()
    assert f('archive_read_support_filter_all',i,ptr)(P)==0
    assert f('archive_read_support_format_7zip',i,ptr)(P)==0
    err=f('archive_error_string',st,ptr)
    def ok(status):
     if status!=0:raise RuntimeError(err(P))
    ok(f('archive_read_open_filename',i,ptr,st,n)(P,b'metadata_only_sparse.7z',4096))
    get=f('archive_read_next_header',i,ptr,c.POINTER(ptr))
    name=f('archive_entry_pathname',st,ptr)
    sz=f('archive_entry_size',c.c_int64,ptr)
    entry=ptr(); out=[]
    while (r:=get(P,c.byref(entry)))!=1:
     ok(r);out.append([name(entry).decode(),sz(entry)])
    f('archive_read_free',i,ptr)(P)
    pathlib.Path('ege_inventory.json').write_text(json.dumps(out,indent=2)+'\n')
    print('members=',len(out),'header_next_offset=',off,'header_next_length=',ln)
    for p,b in out:
     if not p.lower().endswith(('.jpg','.jpeg','.png','.tif','.tiff','.obj','.mtl','.ply')):print(str(b),p)

def videtec():
    from zipfile import ZipFile
    from io import TextIOWrapper
    from statistics import median
    from collections import Counter
    from datetime import datetime, timezone
    from pathlib import Path
    import csv,re,hashlib
    p=Path('videtec_gnss.zip')
    b=p.read_bytes()
    assert hashlib.md5(b).hexdigest()=='4d01432c17163251d313602a7563ebe9'
    with ZipFile(p) as z:
     assert z.testzip() is None
     print('members',len(z.infolist()),'regular',sum(not s.is_dir() for s in z.infolist()))
     for n in z.namelist():
      if not n.endswith('_gps.csv'):continue
      with z.open(n) as raw:
       # Visit timestamps and status only. Do not convert the spatial columns.
       rows=[(int(r['timestamp']),int(r['status'])) for r in csv.DictReader(TextIOWrapper(raw))]
      t=sorted(set(a for a,b in rows)); c=Counter(b for a,b in rows)
      meta=z.read(n.rsplit('/',1)[0]+'/metadata.yaml').decode()
      topics=re.findall(r'^\s+name:\s+(/.*)$',meta,re.M)
      print(n.split('/')[-2],len(rows),len(t),dict(sorted(c.items())),round(median(y-x for x,y in zip(t,t[1:]))/1e6,3),datetime.fromtimestamp(t[0]/1e9,timezone.utc).isoformat(timespec='seconds'),topics)

def openif():
    from collections import Counter
    from hashlib import sha256
    from pathlib import Path
    p=Path('GT_20250213_1Hz.txt')
    raw=p.read_bytes()
    assert sha256(raw).hexdigest()=='97991b3b38855cfb8c25eceefaeaf30ce73a37833a2e2cda7d0416334353d6bc'
    r=[tuple(map(float,l.split()[:3])) for l in raw.decode().splitlines()[2:] if l.strip()]
    print('rows',len(r),'GPS gaps',dict(Counter(b[2]-a[2] for a,b in zip(r,r[1:]))),'UTC/GPS offset',dict(Counter(round((a[2]-a[0])%86400,6) for a in r)))

if __name__ == "__main__":
    {"ege": ege, "videtec": videtec, "openif": openif}[sys.argv[1]]()
