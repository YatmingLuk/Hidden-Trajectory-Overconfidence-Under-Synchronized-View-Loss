"""Capped, exact HTTP byte ranges for selected public Nantes ZIP64 members."""
import hashlib
from pathlib import Path
import re
import struct
import subprocess
import tempfile
import zipfile

URL = "https://zenodo.org/records/12566912/files/Android_GNSS_Dataset_Nantes.zip"
SIZE = 5596780847
LIMIT = 250*1024**2


class Archive:
    def __init__(self, local):
        self.local = Path(local)
        self.local.parent.mkdir(parents=True, exist_ok=True)
        self.spent = 0
        # A sparse ZIP only; missing data blocks are never extracted.
        self.local.write_bytes(b"")
        self.members = {}
        self.hashes = {}
        tail = self.fetch(SIZE-65536, SIZE-1)
        e = tail.rfind(b"PK\x05\x06")
        j = tail.rfind(b"PK\x06\x06", 0, e)
        if j < 0 or e != len(tail)-22:
            raise ValueError("unexpected archive footer")
        _, _, _, _, disk, cd_disk, per_disk, count, cd_len, cd_start = struct.unpack_from("<4sQ2H2I4Q",tail,j)
        if disk or cd_disk or per_disk != count or not 0 < cd_len < 1048576 or cd_start+cd_len > SIZE:
            raise ValueError("unexpected central directory")
        cd = self.fetch(cd_start, cd_start+cd_len-1)
        self.hashes["central_directory_sha256"] = hashlib.sha256(cd).hexdigest()
        with zipfile.ZipFile(self.local) as z:
            files = [i for i in z.infolist() if not i.is_dir()]
            if len(z.infolist()) != count or len({i.filename for i in files}) != len(files):
                raise ValueError("entry count or duplicate names")
            for i in files:
                name = i.filename
                if not re.fullmatch(r"[A-Za-z0-9_./() +,=\-]+",name) or any(n in ("",".","..") for n in name.split("/")):
                    # Index remains complete, unsafe names are never read.
                    continue
                self.members[name] = i

    def fetch(self, start, stop):
        needed = stop-start+1
        if not 0 <= start <= stop < SIZE or self.spent + needed > LIMIT:
            raise ValueError("range outside budget")
        self.spent += needed
        # Distinct query keys avoid caches reusing a previous response range.
        u = f"{URL}?download=1&range_start={start}&range_end={stop}"
        with tempfile.TemporaryDirectory() as td:
            hdr, body = (Path(td)/name for name in ("headers","body"))
            subprocess.run(["curl","-fLsS","--max-time","120","--retry","0","--max-filesize",str(needed),
                            "-r",f"{start}-{stop}","-D",str(hdr),"-o",str(body),u],check=True)
            headers = hdr.read_text().strip().split("\n\n")[-1].splitlines()
            ranges = [x.split(":",1)[1].strip() for x in headers if x.lower().startswith("content-range:")]
            if not re.fullmatch(r"HTTP/\S+ 206(?: .*)?",headers[0]) or ranges != [f"bytes {start}-{stop}/{SIZE}"] or body.stat().st_size!=needed:
                raise ValueError("range reply did not match request")
            b = body.read_bytes()
        with self.local.open("r+b") as f:
            f.seek(start)
            f.write(b)
        return b

    def read(self, name, max_output):
        i = self.members[name]
        if i.file_size > max_output or i.flag_bits & 1:
            raise ValueError("member exceeds admissible output or encrypted")
        p = i.header_offset
        extent = i._end_offset-p
        one_range = 30+i.compress_size <= extent <= i.compress_size + 1024
        h = self.fetch(p,p+extent-1)[:30] if one_range else self.fetch(p,p+29)
        if h[:4] != b"PK\x03\x04":
            raise ValueError("incorrect local header")
        nf, ne = struct.unpack_from("<HH",h,26)
        tail = nf+ne+i.compress_size
        if one_range and 30+tail > extent:
            raise ValueError("local header extends beyond indexed member")
        if not one_range and tail:
            self.fetch(p+30,p+29+tail)
        with zipfile.ZipFile(self.local) as z:
            # Calling read by the exact indexed name also enforces CRC.
            b = z.read(name)
        if len(b) != i.file_size:
            raise ValueError("wrong extracted size")
        self.hashes[name] = hashlib.sha256(b).hexdigest()
        return b
