import re, sys, tempfile
from pathlib import Path
import py7zr
import hashlib
archive, out=map(Path,sys.argv[1:])
assert hashlib.sha256(archive.read_bytes()).hexdigest()=="4c8915b835707ba70c412241ecba212f80e595316d53f2593e94c823dedfcab1"
out.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(dir=out) as td:
    n="Geoloc_ds022023/S1.7z"
    with py7zr.SevenZipFile(archive) as z:
        assert n in z.getnames()
        z.extract(path=td,targets=[n])
    with py7zr.SevenZipFile(Path(td)/n) as z:
        pat=r"S1/TEST_0[23]/(ground_truth/(gt_trajectory|stride_instants)\.csv|raw_measurement/((acceleration|rotation)\.csv|gnss\.ubx))"
        x=[f for f in z.list() if re.fullmatch(pat,f.filename)]
        assert len(x)==10 and sum(f.uncompressed for f in x)<50*1024**2
        assert all(not (f.is_directory or f.is_symlink or f.is_junction or f.is_socket) for f in z.files if re.fullmatch(pat,f.filename))
        z.extract(path=out,targets=[f.filename for f in x])
