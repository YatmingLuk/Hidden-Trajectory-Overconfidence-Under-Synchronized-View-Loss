"""S3 conditional rescue: change only the radar extraction cap, then lock."""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path
from .pmsd_f87_lugano_short import lock, evaluate


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['lock','score'])
    p.add_argument('bag',type=Path)
    p.add_argument('private',type=Path)
    p.add_argument('--out',type=Path)
    x=p.parse_args()
    with sqlite3.connect(x.bag.resolve().as_uri()+'?mode=ro',uri=True) as db:
        if x.stage=='lock':
            o=lock(db,'s3',camera=2,scan_cap_m=8)
            assert o['chosen'] is not None
            o['scan_cap_m']=8
            with x.private.open('x') as f:
                json.dump(o,f,allow_nan=False,indent=2)
            print(hashlib.file_digest(x.private.open('rb'),'sha256').hexdigest())
        else:
            o=json.loads(x.private.read_text())
            assert o['scan_cap_m']==8
            r=evaluate(db,o)
            r['scan_cap_m']=8
            x.out.write_text(json.dumps(r,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
