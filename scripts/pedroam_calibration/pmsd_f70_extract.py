"""Read only the locked WILDTRACK optical strip and calibration; validate ZIP members."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryFile
from zipfile import ZipFile
import zlib

URL="https://documents.epfl.ch/groups/c/cv/cvlab-unit/www/data/Wildtrack/Wildtrack_dataset_full.zip"
SIZE=6807496358
ROOT="Wildtrack_dataset"
TAIL_SHA="b8b4f022aba9fb777545c92ed36b6b65b1b3e60163221957aabe66678adb803e"

def main(work,tailpath):
    work.mkdir(parents=True,exist_ok=True)
    if not tailpath.exists():
        subprocess.run(["curl","-fLsS","--max-time","30","--max-filesize","400000","-r","-400000",URL,"-o",str(tailpath)],check=True)
    b=tailpath.read_bytes()
    assert len(b)==400000 and sha256(b).hexdigest()==TAIL_SHA
    with TemporaryFile() as f:
        f.seek(SIZE-len(b));f.write(b);f.flush()
        with ZipFile(f) as z:
            info={v.filename:v for v in z.infolist()}
    by=[[f"{ROOT}/Image_subsets/C{c}/{j:08d}.png" for j in range(0,61,5)] for c in range(1,6)]
    cal=[f"{ROOT}/calibrations/{typ}/{fn}" for typ,fmt in (("extrinsic","extr"),("intrinsic_zero","intr")) for key in ("CVLab1","CVLab2","CVLab3","CVLab4","IDIAP1") for fn in (f"{fmt}_{key}.xml",)]
    by.append(cal)
    by.append([f"{ROOT}/README.txt"])
    def read_group(pair):
        i,names=pair
        # This archive wraps 32-bit local offsets. For these locked groups the
        # first six are in the first part, README is in the last part.
        off={n:(info[n].header_offset if i==6 else info[n].header_offset%2**32) for n in names}
        start=min(off.values());end=max(off[n]+info[n].compress_size+4096 for n in names)
        assert end-start<45_000_000
        dest=work/f"chunk_{i:d}.bin";hdr=work/f"chunk_{i:d}.headers"
        if not dest.exists():
            subprocess.run(["curl","-fLsS","--max-time","90","--max-filesize",str(end-start),"-r",f"{start}-{end-1}","-D",str(hdr),URL,"-o",str(dest)],check=True)
        assert f"content-range: bytes {start}-{end-1}/{SIZE}" in hdr.read_text().lower()
        raw=dest.read_bytes();assert len(raw)==end-start
        checks=[]
        for name in names:
            q=info[name]; p=off[name]-start
            assert raw[p:p+4]==b"PK\x03\x04"
            n,e=struct.unpack_from("<HH",raw,p+26)
            assert raw[p+30:p+30+n].decode()==name
            s=p+30+n+e
            out=zlib.decompress(raw[s:s+q.compress_size],-15)
            assert len(out)==q.file_size and zlib.crc32(out)==q.CRC
            target=work/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(out)
            checks.append(dict(member=name,sha256=sha256(out).hexdigest(),bytes=len(out),crc32=f"{q.CRC:08x}"))
        return checks
    with ThreadPoolExecutor(max_workers=7) as ex:
        checks=sum(ex.map(read_group,enumerate(by)),[])
    (work/"manifest.json").write_text(json.dumps(checks,indent=2)+"\n")
    print("Verified selected members:",len(checks))

if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
