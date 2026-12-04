"""Reproduce the SHL availability pilot inputs without downloading full archives."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile
import zipfile

URL="http://www.shl-dataset.org/wp-content/uploads/release_SHLDataset_preview_v1/SHLDataset_preview_v1_part3.zip"
SIZE=2281498329
TAIL=524288
CAP=2800000
PREFIX="SHLDataset_preview_v1/"
DAY=PREFIX+"User3/030717/"
MEMBERS={PREFIX+"LICENSE",*(DAY+x for x in
    ("Hand_GPS.txt","Hand_Location.txt","Label.txt","labels_track_main.txt","labels_track_tunnels.txt"))}


def fetch(output):
    output.mkdir(parents=True,exist_ok=False)
    read=0
    with tempfile.TemporaryDirectory() as td, tempfile.TemporaryFile() as f:
        path=Path(td)
        def part(a,b,range_arg):
            nonlocal read
            n=b-a
            if not 0<n<=CAP-read:
                raise ValueError("range budget exceeded")
            subprocess.run(["curl","-fsSL","--max-time","60","--max-filesize",str(n),
                "-D",str(path/"h"),"-r",range_arg,URL,"-o",str(path/"p")],check=True)
            h=(path/"h").read_text()
            if not re.search(rf"(?im)^content-range: bytes {a}-{b-1}/{SIZE}$",h):
                raise ValueError("unexpected range or archive size")
            data=(path/"p").read_bytes()
            if len(data)!=n:
                raise ValueError("truncated data")
            read+=n
            f.seek(a);f.write(data);f.flush()
        part(SIZE-TAIL,SIZE,f"-{TAIL}")
        with zipfile.ZipFile(f) as z:
            meta={v.filename:v for v in z.infolist()}
            off=sorted({v.header_offset for v in meta.values()}|{z.start_dir})
        result={}
        for k in sorted(MEMBERS):
            v=meta[k]
            a=v.header_offset
            b=min(x for x in off if x>a)
            if v.is_dir() or not 0<v.file_size<=100_000_000 or not v.compress_size<=b-a<=v.compress_size+65536:
                raise ValueError("unexpected member")
            part(a,b,f"{a}-{b-1}")
            with zipfile.ZipFile(f) as z:
                data=z.read(k)
            name=k.rsplit("/",1)[-1]
            (output/name).write_bytes(data)
            result[name]=dict(crc32=f"{v.CRC:08x}",sha256=hashlib.sha256(data).hexdigest(),
                              compressed_http_bytes=b-a,uncompressed_bytes=len(data))
    (output/"provenance.json").write_text(json.dumps(dict(archive_bytes=SIZE,downloaded_bytes=read,members=result),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    fetch(p.parse_args().out)
