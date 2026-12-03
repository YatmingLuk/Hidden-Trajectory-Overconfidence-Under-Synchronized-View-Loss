"""Bounded extraction of named ordinary files from published HTTP byte ranges."""
import hashlib, tempfile, urllib.request, zipfile
from pathlib import Path
from pathlib import PurePosixPath

def fetch_ranges(url,size,names,out,max_bytes=40*1024**2,tail_bytes=131072):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    total=0
    def get(lo,hi):
        nonlocal total
        amount=hi-lo
        if not 0<amount<=max_bytes-total:raise ValueError('range budget exceeded')
        request=urllib.request.Request(url,headers={'Range':f'bytes={lo}-{hi-1}','Accept-Encoding':'identity'})
        with urllib.request.urlopen(request,timeout=50) as response:
            if response.status!=206 or response.headers.get('Content-Range')!=f'bytes {lo}-{hi-1}/{size}':
                raise ValueError('range not honored; refusing whole archive')
            data=response.read(amount+1)
        if len(data)!=amount:raise ValueError('truncated range')
        total+=amount
        return data
    if not 22 <= tail_bytes <= min(2*1024**2,size):raise ValueError("invalid ZIP tail budget")
    lo=size-tail_bytes
    tail=get(lo,size)
    records=[]
    with tempfile.TemporaryFile() as f:
        f.seek(lo);f.write(tail);f.flush()
        with zipfile.ZipFile(f) as z:
            items={m.filename:m for m in z.infolist()}; offsets=sorted([m.header_offset for m in items.values()]+[z.start_dir])
        for n in names:
            m=items[n]
            p=PurePosixPath(n)
            if p.is_absolute() or '..' in p.parts or len(p.parts)<2 or m.is_dir() or not 0<m.file_size<=120*1024**2:
                raise ValueError('not a selected ordinary bounded file')
            start=m.header_offset
            stop=min(v for v in offsets if v>start)
            if not m.compress_size<=stop-start<=m.compress_size+65536:raise ValueError('unexpected ZIP boundary')
            b=get(start,stop)
            f.seek(start);f.write(b);f.flush()
            with zipfile.ZipFile(f) as z:dat=z.read(n) # zipfile verifies CRC
            path=out/Path(*p.parts)
            path.parent.mkdir(parents=True,exist_ok=True)
            if path.exists():
                if path.read_bytes()!=dat:raise FileExistsError(path)
            else:
                with path.open('xb') as file:file.write(dat)
            records.append(dict(path=n,bytes=len(dat),crc32=f'{m.CRC:08x}',sha256=hashlib.sha256(dat).hexdigest()))
    return dict(downloaded_bytes=total,member_checks=records)
