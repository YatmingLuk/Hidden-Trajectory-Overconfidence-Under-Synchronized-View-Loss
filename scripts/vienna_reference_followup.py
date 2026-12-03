"""Audit at most one phone chosen exclusively from frozen reference triage."""
import argparse
import hashlib
import json
from pathlib import Path

from scripts.vienna_inventory import selected
from scripts.vienna_winter import run_one

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--raw",type=Path,required=True)
    a.add_argument("--screen",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    a.add_argument("--download",action="store_true")
    p=a.parse_args()
    screening=p.screen.read_bytes()
    trace=json.loads(screening)
    n=trace["chosen_phone_candidate"]
    if n is None:
        raise ValueError("frozen triage has no accepted candidate")
    inv=json.loads((p.raw/"screen_inventory.json").read_text())
    ds=inv["cases"][n]
    paths=[ds[k] for k in ("desc","ref","phone")]
    if p.download:
        check=selected("april",p.raw,[ds["phone"]],max_bytes=12*1024**2)
        (p.raw/"phone_fetch_check.json").write_text(json.dumps(check,indent=2)+"\n")
    result=run_one(p.raw,n,paths=paths)
    data=dict(reference_screen_sha256=hashlib.sha256(screening).hexdigest(),
              run=n,date=ds["date"],scope="One qualified rig run; no model score or verified person cohort",
              result=result,exact_phone_extraction=json.loads((p.raw/"phone_fetch_check.json").read_text()))
    p.out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
