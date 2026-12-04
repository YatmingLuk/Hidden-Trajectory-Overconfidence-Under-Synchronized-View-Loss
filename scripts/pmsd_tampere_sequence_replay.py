"""Apply frozen F26 sequence models and pads to the two matched Tampere walks."""
import argparse
import hashlib
import json
from pathlib import Path

import torch

from pmsd.decision_kernel import calibration
from scripts.pmsd_native_sequence_pilot import (
    ARCHIVE, README, EXPECTED, SEEDS, batch_predict, evaluate,
    model_fit, setup, sha, take_uliss, training, windows,
)
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_shared_support import S3, S4, audit

def read(p):
    return json.loads(Path(p).read_text())

def state_digest(model):
    h=hashlib.sha256()
    for k,v in sorted(model.state_dict().items()):
        h.update(k.encode()+b"\0")
        h.update(str(tuple(v.shape)).encode()+b"\0")
        h.update(v.detach().cpu().contiguous().numpy().tobytes())
    return h.hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","uliss","archive","readme","tampere"):
        parser.add_argument("--"+k,type=Path,required=True)
    a=parser.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README
    record=read("results/round16_vienna_score.json")["extraction"]["member_checks"]
    assert read(a.vienna/"r16_manifest.json")["member_checks"]==record
    assert all(sha(a.vienna/m["path"])==m["sha256"] for m in record)
    bases=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    inputs={n:setup(a.vienna,n) for n in EXPECTED}
    assert all(d[-1]["pass"] for d in inputs.values())
    src={n:windows(d,bases["vienna_r16"]["archived_support"][n]) for n,d in inputs.items()}
    cal=take_uliss(a.uliss,(2,3),bases,"S1")
    old_test=take_uliss(a.uliss,(4,5,6),bases,"S2")
    assert tuple(map(lambda g:sum(map(len,g.values())),(src,cal,old_test)))==(28,9,26)
    original=read("results/pmsd_native_sequence_pilot.json")

    archived=read("results/pmsd_tampere_shared_support.json")
    manifest=read(a.tampere/"f11_manifest.json")["member_checks"]
    assert manifest==archived["manifest"]["member_checks"]
    assert all(sha(a.tampere/m["path"])==m["sha256"] for m in manifest)
    fixed={}
    for s in (S3,S4):
        d={}
        measured=audit(a.tampere,s,collect_fixed=d)
        assert measured==archived["walks"][s]
        assert len(d)==2 and all(len(v)==measured["windows"]["both_rover_brackets_fix"] for v in d.values())
        assert all(list(x)==list(y) for (x,_),(y,_) in zip(d["pixel"],d["oneplus"],strict=True))
        fixed[s]=d
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    t=training(src)
    out={}
    parity=0
    for seed in SEEDS:
        out[seed]={}
        for arch in ("transformer","bigru"):
            out[seed][arch]={}
            for variant in ("full","a_only"):
                model=model_fit(arch,variant,seed,*t)
                old=evaluate(cal,old_test,model,variant)
                assert old==original["results"][str(seed)][arch][variant],(seed,arch,variant)
                parity+=1
                pad=old["calibration"]["adjustment"]
                results={}
                for s,by_device in fixed.items():
                    results[s]={}
                    for device,rows in by_device.items():
                        q=batch_predict(model,rows,variant)
                        scores={phase:score(q,p) for phase,p in (("raw",0),("padded",pad))}
                        for stage in scores.values():
                            for cell in stage.values():
                                cell["nominal_gaps"]=[cell[k][0]-.9 for k in ("sync","shifted")]
                                if variant=="a_only":
                                    assert max(abs(v) for v in cell["delta"])<=1e-12
                        results[s][device]=scores
                out[seed][arch][variant]={"regenerated_state_sha256":state_digest(model),
                                           "unchanged_ULISS_S1_pad_m":pad,"tampere":results}
    print(json.dumps({"scope":"Frozen source-only transfer to two Tampere backpack walks, descriptive, no S9",
        "pytorch":torch.__version__,"F26_exact_output_parity_model_variant_count":parity,
        "metric_order":["coverage","width_m","absolute_error_of_predictive_median_m","90pct_interval_score_m"],
        "walk_windows":{s:len(d["pixel"]) for s,d in fixed.items()},"results":out},
        separators=(",",":"),allow_nan=False))
if __name__=="__main__":
    main()

