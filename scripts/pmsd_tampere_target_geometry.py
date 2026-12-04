"""Decompose the physical midpoint label disagreement in the fixed F11 panel."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

from scripts.pmsd_tampere_shared_support import S3,S4,audit


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tampere",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    f11=json.loads(Path("results/pmsd_tampere_shared_support.json").read_text())
    manifest=json.loads((a.tampere/"f11_manifest.json").read_text())
    if manifest["member_checks"]!=f11["manifest"]["member_checks"]:
        raise ValueError("Tampere manifest mismatch")
    for m in manifest["member_checks"]:
        if hashlib.sha256((a.tampere/m["path"]).read_bytes()).hexdigest()!=m["sha256"]:
            raise ValueError("changed source bytes")
    result={}
    for s in (S3,S4):
        geometry=[]
        measures=audit(a.tampere,s,collect_geometry=geometry)
        if measures!=f11["walks"][s] or len(geometry)!=measures["windows"]["both_rover_brackets_fix"]:
            raise ValueError("F11 support changed")
        a0=np.asarray(geometry)
        result[s]=dict(windows=len(a0),signed_mean_m=a0.mean(axis=0).tolist(),
                       abs_median_m=np.median(np.abs(a0),axis=0).tolist(),
                       abs_mean_m=np.mean(np.abs(a0),axis=0).tolist(),
                       abs_p95_m=np.quantile(np.abs(a0),.95,axis=0).tolist(),
                       terms_oppose=int(np.count_nonzero(a0[:,1]*a0[:,2]<0)),
                       abs_axis_dominates=int(np.count_nonzero(np.abs(a0[:,1])>np.abs(a0[:,2]))))
    a.out.write_text(json.dumps(dict(scope="Physical midpoint-label decomposition; not prediction or score attribution",
                                    columns=["pixel_minus_oneplus_label","chord_axis","chord_midpoint_translation"],
                                    walks=result),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
