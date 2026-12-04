import argparse,json,tempfile,zipfile
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import urllib.request
from hashlib import sha256
TOTAL=4095161822
args=argparse.ArgumentParser()
args.add_argument("--work",type=Path,required=True,help="directory with tju.url and tju.tail from the public download")
args.add_argument("--panel",choices=("first","expansion"),default="first")
ns=args.parse_args()
p=ns.work
url=(p/"tju.url").read_text().strip()
tail=(p/"tju.tail").read_bytes()
def get(start,end):
    req=urllib.request.Request(url,headers={"Range":f"bytes={start}-{end-1}","Accept-Encoding":"identity"})
    with urllib.request.urlopen(req,timeout=50) as r:
        assert r.status==206 and r.headers.get("Content-Range")==f"bytes {start}-{end-1}/{TOTAL}",(r.status,r.headers.get("Content-Range"))
        b=r.read(end-start+1)
        assert len(b)==end-start
    return b
with tempfile.TemporaryFile() as f:
    f.seek(TOTAL-len(tail)); f.write(tail);f.flush()
    with zipfile.ZipFile(f) as z:
        items=z.infolist(); offsets=sorted([i.header_offset for i in items]+[z.start_dir])
        groups=defaultdict(list)
        for i in items:
            if i.filename.endswith('/data.h5'):
                _,dev,ts,_=i.filename.split('/')
                groups[(dev,ts[:8])].append(i)
        select={("Mate20","24_10_12"),("Mate20","24_10_13"),("Mate20","24_10_16"),("Oneplus9r","23_05_03")}
        n={i.filename:i for i in items}
        if ns.panel=="expansion":
            select={("Mate30_2","23_04_19"),("Mate40E","23_04_25"),("Nova9Pro","23_03_12"),("Mi8","01_12_12")}
        sample=[min(groups[k],key=lambda i:(i.compress_size,i.filename)) for k in sorted(select)]
        selected=sample+[n[i.filename.removesuffix("data.h5")+"info.yaml"] for i in sample]+[n["TJU_IMU_DS/"+k+".txt"] for k in ("train","test")]
        total=sum(i.compress_size for i in selected)
        assert total < 120*1024**2,total
        idx={k:v for k,v in zip(offsets,offsets[1:])} 
        print('selected compressed bytes',total,flush=True)
        def one(i):
            q=p/"extract"/i.filename
            q.parent.mkdir(parents=True,exist_ok=True)
            x=i.header_offset; e=idx[x]
            assert i.compress_size<=e-x<=i.compress_size+8192
            b=get(x,e)
            with tempfile.TemporaryFile() as fp:
                fp.seek(TOTAL-len(tail));fp.write(tail);fp.seek(x);fp.write(b);fp.flush()
                with zipfile.ZipFile(fp) as zz:
                    data=zz.read(i.filename)
            q.write_bytes(data)
            return dict(path=i.filename,compressed=i.compress_size,size=len(data),sha256=sha256(data).hexdigest())
        with ThreadPoolExecutor(max_workers=6) as ex:
            rows=list(ex.map(one,selected))
        (p/("tju_archive_"+ns.panel+".json")).write_text(json.dumps(dict(bytes=TOTAL,trace_files=sum(map(len,groups.values())),group_folder_counts={dev+"/"+d:len(v) for (dev,d),v in groups.items()},members=rows),indent=2)+"\n")
        print([(x['path'],x['size']) for x in rows])
