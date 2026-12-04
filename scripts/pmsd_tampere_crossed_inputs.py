"""F13 crossed-input replay: never exchange the position-frame target with B."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from scripts.pmsd_real_neural_pilot import predict, score, transform
from scripts.pmsd_tampere_shared_support import S3, S4, audit

DEVICES=("pixel","oneplus")


def cross_rows(a,b):
    out=[]
    mismatch=0
    total=0
    range_abs=[]
    for (xa,y),(xb,_) in zip(a,b,strict=True):
        if set(xa)!=set(xb):
            raise ValueError("common signed offsets changed")
        new={}
        for k,u in xa.items():
            v=xb[k]
            z=u.copy()
            z[:,[1,3]]=v[:,[1,3]]
            assert np.array_equal(z[:,[0,2]],u[:,[0,2]])
            flags=np.array_equal(z[:,3],u[:,3])
            if flags:
                assert np.array_equal(transform(z,"mask_only"),transform(u,"mask_only"))
            mismatch+=not flags
            total+=1
            valid=(u[:,3]==1)&(v[:,3]==1)
            range_abs.extend(np.abs(z[valid,1]-u[valid,1]))
            new[k]=z
        out.append((new,y))
    return out,dict(payloads=total,b_flag_disagreements=mismatch,
                      jointly_present_value_difference_median_mps2=float(np.median(range_abs)))


def read(p):
    return json.loads(p.read_text())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("tampere","frozen","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    f09=read(Path("results/pmsd_real_neural_pilot.json"))
    for file,key in (("weights","frozen_weight_sha256"),("calibration","calibration_sha256")):
        if hashlib.sha256((a.frozen/(file+".json")).read_bytes()).hexdigest()!=f09[key]:
            raise ValueError("F09 artifact SHA mismatch")
    s11=read(Path("results/pmsd_tampere_shared_support.json"))
    manifest=read(a.tampere/"f11_manifest.json")
    if manifest["member_checks"]!=s11["manifest"]["member_checks"]:
        raise ValueError("Tampere manifest mismatch")
    for m in manifest["member_checks"]:
        if hashlib.sha256((a.tampere/m["path"]).read_bytes()).hexdigest()!=m["sha256"]:
            raise ValueError("modified Tampere member")
    s12=read(Path("results/pmsd_tampere_frozen_neural.json"))
    weights=read(a.frozen/"weights.json")
    pads=read(a.frozen/"calibration.json")
    out={}
    for walk in (S3,S4):
        native={}
        chk=audit(a.tampere,walk,collect_fixed=native)
        if chk!=s11["walks"][walk] or not native:
            raise ValueError("F11 support no longer reproduces")
        rows={}
        for A in DEVICES:
            for B in DEVICES:
                batch,checks=cross_rows(native[A],native[B])
                z={}
                for v in ("full","mask_only"):
                    pred=predict(batch,v,weights[v]["parameters"])
                    z[v]={"raw":score(pred,0),"adjusted":score(pred,pads[v]["adjustment"],v=="full")}
                    if A==B and z[v]!=s12["results"][walk][v][A]:
                        raise ValueError("native result differs from F12")
                    if v=="mask_only" and checks["b_flag_disagreements"]==0 and z[v]!=s12["results"][walk][v][A]:
                        raise ValueError("B values changed mask-only result")
                rows[A+"_"+B]={"position":A,"inertial":B,"checks":checks,"scores":z}
        out[walk]=rows
    a.out.write_text(json.dumps(dict(scope="Frozen F09 crossed A/B same-walk sensor-input intervention; no inference",
           weights_sha256=f09["frozen_weight_sha256"],results=out),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    main()

