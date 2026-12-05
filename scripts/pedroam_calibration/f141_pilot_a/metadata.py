import ctypes as C, ctypes.util,json, pathlib,struct,sys
from collections import Counter
lib=C.CDLL(ctypes.util.find_library('archive'))
def f(name,args,res):
    q=getattr(lib,name);q.argtypes=args;q.restype=res;return q
V=C.c_void_p;B=C.c_char_p;I=C.c_int
new=f('archive_read_new',[],V)
fmt=f('archive_read_support_format_7zip',[V],I)
op=f('archive_read_open_filename',[V,B,C.c_size_t],I)
nxt=f('archive_read_next_header',[V,C.POINTER(V)],I)
skip=f('archive_read_data_skip',[V],I)
err=f('archive_error_string',[V],B)
name=f('archive_entry_pathname',[V],B)
size=f('archive_entry_size',[V],C.c_longlong)
free=f('archive_read_free',[V],I)
def list7z(path):
    a=new();p=V()
    try:
        assert fmt(a)==0
        if op(a,str(path).encode(),65536)!=0:raise RuntimeError(err(a))
        xs=[]
        while True:
            k=nxt(a,C.byref(p))
            if k==1:break
            if k!=0:raise RuntimeError(err(a),len(xs))
            xs.append((name(p).decode('utf-8','replace'),size(p)))
            k=skip(a)
            if k!=0:raise RuntimeError(err(a),len(xs))
        return xs
    finally:free(a)
def run(h,t,n,p):
    hdr=pathlib.Path(h).read_bytes();tail=pathlib.Path(t).read_bytes()
    if hdr[:6]!=b'7z\xbc\xaf\x27\x1c':raise ValueError('bad magic')
    off,hsize,crc=struct.unpack_from('<QQI',hdr,12)
    if off+32+hsize!=n:raise ValueError(('header does not match release size',off,hsize,n))
    with open(p,'wb') as f:
        f.write(hdr);f.seek(n-len(tail));f.write(tail)
    return list7z(p)
if __name__=='__main__':
    _,head,tail,tot,path,out=sys.argv
    x=run(head,tail,int(tot),path)
    sel=[(n,s) for n,s in x if n.lower().endswith(('.txt','.csv','.json','.md','.rtk','.kml','.gpx','.pos'))]
    counts=Counter(pathlib.PurePosixPath(n).suffix.lower() or '(none)' for n,_ in x)
    print(len(x),counts,sel[:40])
    pathlib.Path(out).write_text(json.dumps(dict(entries=len(x),suffix_counts=counts,nonimage_text_members=sel),indent=2)+'\n')
