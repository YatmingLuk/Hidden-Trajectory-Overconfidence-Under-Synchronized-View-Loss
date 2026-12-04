"""Same-device raw records, doubled on the two common observed chord frames."""
import argparse
import hashlib
import json
from pathlib import Path

from scripts.pmsd_real_neural_pilot import predict,score
from scripts.pmsd_tampere_shared_support import S3,S4,audit

DEVICES=("pixel","oneplus")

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
        frame={}
        chk=audit(a.tampere,walk,collect_frames=frame)
        if chk!=s11["walks"][walk] or len(frame)!=4:
            raise ValueError("F11 support no longer reproduces")
        rows={}
        for source in DEVICES:
            for chord in DEVICES:
                batch=frame[source,chord]
                z={}
                for v in ("full","mask_only","a_only"):
                    pred=predict(batch,v,weights[v]["parameters"])
                    z[v]={"raw":score(pred,0),"adjusted":score(pred,pads[v]["adjustment"],v=="full")}
                    if source==chord and z[v]!=s12["results"][walk][v][source]:
                        raise ValueError("native result changed from F12")
                rows[source+"_"+chord]={"signal_device":source,"chord_device":chord,"scores":z}
        out[walk]=rows
    a.out.write_text(json.dumps(dict(scope="Frozen F09 paired chord-frame substitution; no inference",
           weights_sha256=f09["frozen_weight_sha256"],results=out),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    main()

