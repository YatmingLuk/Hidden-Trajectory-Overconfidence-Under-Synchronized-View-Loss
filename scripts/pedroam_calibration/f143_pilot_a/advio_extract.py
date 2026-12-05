"""CRC-verified selective ADVIO archives; no dense trajectory or video extracted."""
import hashlib, json, pathlib, subprocess, tempfile, zipfile, sys
from concurrent.futures import ThreadPoolExecutor
CAP=40*1024**2
def fetch(url,total,lo,hi):
    with tempfile.NamedTemporaryFile() as h:
        data=subprocess.run(['curl','-fsSL','--max-time','55','--range',f'{lo}-{hi-1}',
                      '-D',h.name,url+f'?download=1&part=f143-{lo}'],capture_output=True,check=True).stdout
        head=pathlib.Path(h.name).read_text().lower().splitlines()
    if f'content-range: bytes {lo}-{hi-1}/{total}' not in head or len(data)!=hi-lo:
        raise ValueError((url,total,lo,hi,len(data)))
    return data
def one(file,root):
    size=file['size']; items={}; base=root/file['key'].removesuffix('.zip');base.mkdir(parents=True,exist_ok=True)
    u=file['links']['self'];tail=min(size,2*1024**2);total=tail
    with tempfile.TemporaryFile() as fd:
        fd.seek(size-tail);fd.write(fetch(u,size,size-tail,size));fd.flush()
        with zipfile.ZipFile(fd) as z:
            info={a.filename:a for a in z.infolist()}
            offsets=sorted([x.header_offset for x in info.values()]+[z.start_dir])
        for wanted in ('platform-locations.csv','accelerometer.csv','fixpoints.csv'):
            matches=[n for n in info if pathlib.PurePosixPath(n).name.casefold()==wanted]
            if not matches:
                items[wanted]=None;continue
            [name]=matches
            m=info[name];a=m.header_offset;b=min(x for x in offsets if x>a)
            total+=b-a
            if total>CAP or m.file_size>16*1024**2:raise ValueError('budget')
            fd.seek(a);fd.write(fetch(u,size,a,b));fd.flush()
            with zipfile.ZipFile(fd) as z:d=z.read(name)
            (base/wanted).write_bytes(d)
            items[wanted]=dict(bytes=len(d),sha256=hashlib.sha256(d).hexdigest(),crc32=f'{m.CRC:08x}')
    return {file['key']:dict(archive_size=size,range_bytes=total,selected_members=items,archive_entries=len(info),csv_members=[n for n in info if n.lower().endswith('.csv') and 'point-cloud-' not in n],dense_pose_opened=False)}
if __name__=='__main__':
    _,meta,dest,out=sys.argv
    j=json.loads(pathlib.Path(meta).read_text());assert j['id']==1476931
    files=[x for x in j['files'] if x['key'] in {f'advio-{n}.zip' for n in range(20,24)}]
    with ThreadPoolExecutor(max_workers=4) as p:
        r={k:v for a in p.map(lambda x:one(x,pathlib.Path(dest)),files) for k,v in a.items()}
    pathlib.Path(out).write_text(json.dumps(r,sort_keys=True,indent=2)+'\n')
    print(list(r))
