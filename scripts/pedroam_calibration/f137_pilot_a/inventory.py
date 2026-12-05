"""Inspect public ZIP directory without reading trajectory values."""
import sys,urllib.request,zipfile,tempfile,json,hashlib
from pathlib import Path
for k in ('20594004','8340005'):
    j=json.loads(Path(k+'.json').read_text()); out=[]
    for f in j['files']:
        n=f['size'];m=1<<20;lo=max(0,n-m);url=f['links']['self']
        q=urllib.request.Request(url,headers={'Range':f'bytes={lo}-{n-1}','Accept-Encoding':'identity'})
        with urllib.request.urlopen(q,timeout=35) as h:
            assert h.status==206 and h.headers['Content-Range']==f'bytes {lo}-{n-1}/{n}'
            raw=h.read(m+1)
        assert len(raw)==n-lo
        with tempfile.TemporaryFile() as fd:
            fd.seek(lo);fd.write(raw);fd.flush()
            with zipfile.ZipFile(fd) as z:
                names=[dict(name=i.filename,size=i.file_size) for i in z.infolist() if not i.is_dir()]
        out.append(dict(archive=f['key'],size=n,footer_sha=hashlib.sha256(raw).hexdigest(),members=names))
        print(k,f['key'],len(names),[x['name'] for x in names if any(b in x['name'].lower() for b in ('readme','ref','ground','truth','gps','novatel','walk','fast','slow'))][:35],flush=True)
    Path(k+'_inventory.json').write_text(json.dumps(out,indent=2)+'\n')
