"""Apply frozen F87 geometry/budget support to the farther s3 walk, per camera."""
import argparse
import json
import sqlite3
from pathlib import Path

from .pmsd_f87_lugano_short import lock


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bag',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    result={}
    with sqlite3.connect(a.bag.resolve().as_uri()+'?mode=ro',uri=True) as db:
        for i in (2,1):
            x=lock(db,'s3',camera=i)
            # Support only. No person reference coordinates are used.
            result[str(i)]={'screen':x['supports'],'admitted':bool(x['chosen']),
                            'max_agreeing_cells':max(sum(v is not None and v<=.50 for v in y['separation_m']) for y in x['supports'])}
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
