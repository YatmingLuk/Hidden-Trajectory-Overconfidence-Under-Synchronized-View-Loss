"""Verify and selectively extract only the 30 needed files in the ULISS v2 release."""
from pathlib import Path
import argparse
import hashlib
import re
import tempfile
import py7zr

def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    assert hashlib.sha256(a.archive.read_bytes()).hexdigest()=='4c8915b835707ba70c412241ecba212f80e595316d53f2593e94c823dedfcab1'
    a.out.mkdir(exist_ok=False)
    with tempfile.TemporaryDirectory(dir=a.out) as td:
        base=Path(td)
        with py7zr.SevenZipFile(a.archive) as z:
            names=['Geoloc_ds022023/S1.7z','Geoloc_ds022023/S2.7z']
            assert set(names)<=set(z.getnames())
            z.extract(path=base,targets=names)
        for n in names:
            with py7zr.SevenZipFile(base/n) as z:
                pattern=r'S[12]/TEST_0[1-6]/(ground_truth/(gt_trajectory|stride_instants)\.csv|raw_measurement/((acceleration|rotation)\.csv|gnss\.ubx))'
                sel=[f for f in z.list() if re.fullmatch(pattern,f.filename)]
                assert len(sel)==15 and sum(f.uncompressed for f in sel)<100*1024**2
                assert all(not (f.is_directory or f.is_symlink or f.is_junction or f.is_socket) for f in z.files if re.fullmatch(pattern,f.filename))
                z.extract(path=a.out,targets=[f.filename for f in sel])
if __name__=='__main__': main()
