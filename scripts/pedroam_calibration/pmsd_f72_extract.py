"""CRC-verified WILDTRACK fresh optical episode slices; no official fused labels."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import json
import struct
import subprocess
import sys
from tempfile import TemporaryFile
from zipfile import ZipFile
import zlib

from scripts.pedroam_calibration.pmsd_f70_extract import URL,SIZE,ROOT,TAIL_SHA


def run(work, tail, first=100):
    work.mkdir(parents=True,exist_ok=True)
    if not tail.exists():
        subprocess.run(["curl","-fLsS","--max-time","30","--max-filesize","400000",
                       "-r","-400000",URL,"-o",str(tail)],check=True)
    b=tail.read_bytes()
    assert len(b)==400000 and sha256(b).hexdigest()==TAIL_SHA
    with TemporaryFile() as f:
        f.seek(SIZE-len(b));f.write(b);f.flush()
        with ZipFile(f) as z:
            info={v.filename:v for v in z.infolist()}
    img=[[f"{ROOT}/Image_subsets/C{c}/{j:08d}.png" for j in range(first,first+41,5)] for c in (1,3,4,6)]
    cal=[f"{ROOT}/calibrations/{kind}/{prefix}_{id}.xml"
         for kind,prefix in (("extrinsic","extr"),("intrinsic_zero","intr"))
         for id in ("CVLab1","CVLab3","CVLab4","IDIAP2")]
    def get(group):
        i,names=group
        off={n:(info[n].header_offset%2**32 if i!=3 else info[n].header_offset) for n in names}
        start=min(off.values());stop=max(off[n]+info[n].compress_size+4096 for n in names)
        assert stop-start<33_000_000
        f=work/f"range_{i}.bin";h=work/f"range_{i}.headers"
        if not f.exists():
            subprocess.run(["curl","-fLsS","--max-time","45","--max-filesize",str(stop-start),
                            "-r",f"{start}-{stop-1}","-D",str(h),URL,"-o",str(f)],check=True)
        assert f"content-range: bytes {start}-{stop-1}/{SIZE}" in h.read_text().lower()
        raw=f.read_bytes();assert len(raw)==stop-start
        rows=[]
        for name in names:
            q=info[name]; p=off[name]-start
            assert raw[p:p+4]==b"PK\x03\x04"
            n,e=struct.unpack_from("<HH",raw,p+26)
            assert raw[p+30:p+30+n].decode()==name
            j=p+30+n+e
            out=zlib.decompress(raw[j:j+q.compress_size],-15)
            assert len(out)==q.file_size and zlib.crc32(out)==q.CRC
            path=work/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(out)
            rows.append(dict(path=name,sha256=sha256(out).hexdigest(),crc32=f'{q.CRC:08x}',bytes=len(out)))
        return rows
    with ThreadPoolExecutor(max_workers=5) as e:
        a=sum(e.map(get,enumerate([*img,cal])),[])
    (work/'manifest.json').write_text(json.dumps(a,indent=2)+'\n')
    print('verified members',len(a))

if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 100)
