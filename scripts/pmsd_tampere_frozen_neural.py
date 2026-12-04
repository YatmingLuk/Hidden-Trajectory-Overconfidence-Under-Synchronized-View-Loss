"""Score hash-identical F09 weights on common, fixed-reference Tampere windows."""
import argparse
import hashlib
import json
from pathlib import Path

from scripts.pmsd_real_neural_pilot import VARIANTS, EXPECTED, windows, setup, train, dump, predict, score
from scripts.pmsd_tampere_shared_support import S3, S4, audit

def open_json(p):
    return json.loads(p.read_text())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","tampere","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    f09=open_json(Path("results/pmsd_real_neural_pilot.json"))
    reference=open_json(Path("results/round16_vienna_score.json"))["extraction"]["member_checks"]
    if open_json(a.vienna/"r16_manifest.json")["member_checks"]!=reference:
        raise ValueError("Vienna member provenance mismatch")
    supports=open_json(Path("results/pmsd_mirrored_real_scores.json"))["symmetric_offsets_only"]["cohorts"]["vienna_r16"]
    groups={}
    for n in EXPECTED:
        d=setup(a.vienna,n)
        assert d[-1]["pass"]
        groups[n]=windows(d,supports["archived_support"][n])
    weights={v:train(groups,v) for v in VARIANTS}
    same=dump(a.out/"weights.json",weights)
    if same!=f09["frozen_weight_sha256"]:
        raise ValueError("regenerated weights are not the frozen F09 weights")
    pads=f09["calibration"]
    if dump(a.out/"calibration.json",pads)!=f09["calibration_sha256"]:
        raise ValueError("stored F09 pads did not reproduce their original file digest")
    archived=open_json(Path("results/pmsd_tampere_shared_support.json"))
    current=open_json(a.tampere/"f11_manifest.json")
    if current["member_checks"]!=archived["manifest"]["member_checks"]:
        raise ValueError("Tampere member provenance mismatch")
    # Verify actual on-disk input identities, not only a manifest.
    for m in current["member_checks"]:
        if hashlib.sha256((a.tampere/m["path"]).read_bytes()).hexdigest()!=m["sha256"]:
            raise ValueError("modified archive member")
    out={}
    for s in (S3,S4):
        fixed={}
        measured=audit(a.tampere,s,collect_fixed=fixed)
        if measured!=archived["walks"][s]:
            raise ValueError("F11 window and offset support changed")
        n=measured["windows"].get("both_rover_brackets_fix",0)
        if n==0:
            out[s]={"withheld":"no common fixed reference windows"}
            continue
        if len(fixed)!=2 or any(len(w)!=n for w in fixed.values()):
            raise ValueError("paired device denominator changed")
        if any(list(x)!=list(y) for (x,_),(y,_) in zip(fixed["pixel"],fixed["oneplus"],strict=True)):
            raise ValueError("paired device offsets differ")
        row={}
        for v in VARIANTS:
            row[v]={}
            for device,w in fixed.items():
                pred=predict(w,v,weights[v]["parameters"])
                row[v][device]={"raw":score(pred,0),"adjusted":score(pred,pads[v]["adjustment"],v=="full")}
        out[s]=row
    dump(a.out/"scores.json",dict(scope="Paired-device frozen F09 external diagnostic; not S9 or station results",
          weight_sha256=same,calibration=pads,results=out))
if __name__=="__main__":
    main()

