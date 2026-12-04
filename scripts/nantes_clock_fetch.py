"""Fetch only the public members required by N1/N2 into private scratch."""
import argparse
import json
from pathlib import Path

from scripts.nantes_ppk_admission import PREFIX, REF, SENSOR_FILES
from scripts.nantes_range import Archive


def fetch(root):
    a=Archive(root/"clock.sparse.zip")
    out=root/"clock"
    out.mkdir(exist_ok=True)
    pre=[x for x in a.members if x.startswith(PREFIX+REF.rsplit("/",1)[0]+"/")]
    rover=[x for x in pre if "/Rinex Rover/" in x and x.endswith(".24O")]
    log=[x for x in pre if x.rsplit("/",1)[-1].startswith("NMND") and x.endswith(".LOG")]
    if len(rover)!=6 or len(log)!=6:
        raise ValueError("unexpected receiver file census")
    paths={out/x.rsplit("/",1)[-1]:x for x in rover+log+[PREFIX+REF+".proj"]}
    paths.update({out/f"A{i}_Raw.csv":PREFIX+f"S1/A{i}/GP7/Raw.csv" for i in SENSOR_FILES})
    paths.update({root/f.replace("/","_"):PREFIX+f for f in [
        REF+".gga",REF+".gpx",*(f for files in SENSOR_FILES.values() for f in files)]})
    for p,x in sorted(paths.items()):
        p.write_bytes(a.read(x,28<<20))
    (out/"manifest.json").write_text(json.dumps(
        dict(bytes_transferred=a.spent,digests=a.hashes),indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_cloud_scratch",type=Path)
    args=p.parse_args()
    fetch(args.private_cloud_scratch)
