"""Check whether F28/F56 can reveal a native row that defines the held-out target."""
import argparse
from pathlib import Path
import json
import numpy as np
from pmsd.remote_zip import fetch_ranges
from pmsd.tampere import NS, reference
from scripts.pmsd_tampere_shared_support import S3, S4, members
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import (
    ARCHIVE_API, BASE, SIZE, MEMBERS as M51, digest, read,
)
from scripts.pedroam_calibration.pmsd_f52_campus_holdouts import MEMBERS as M52

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    names={s:members(s)["reference"] for s in (S3,S4)}
    names.update({k:v[1] for k,v in {**M51,**M52}.items() if k!="xiaomi11t"})
    assert len(names)==5
    pinned=read(BASE/"results/round05_tampere_cohort.json")["source"]["member_checks"]
    byname={m["path"]:m for m in pinned if m["path"] in names.values()}
    assert len(byname)==5
    if a.download:
        got=fetch_ranges(ARCHIVE_API,SIZE,list(names.values()),a.raw,max_bytes=3*1024**2)
        assert {m["path"]:m for m in got["member_checks"]}==byname
    for k,n in names.items():
        assert digest(a.raw/n)==byname[n]["sha256"]
        t,*_=reference(a.raw/n)
        assert np.count_nonzero(t%NS)==0, "Off-grid epochs require the actual selected-row audit."
        assert np.min(np.diff(t))>=NS
        print(f"{k}: {len(t)} epochs; all on exact UTC seconds")
    # F28/F56 construct integer-second midpoints; the reference bracket cap is
    # 1.25 s. Nonexact brackets on this grid have a span of at least 2 s.
    # Thus every admitted target is an exact sample in the masked midpoint cell.
    print("F28/F56: source-row overlap impossible under the published grid and bracket rules")

if __name__=="__main__":
    main()
