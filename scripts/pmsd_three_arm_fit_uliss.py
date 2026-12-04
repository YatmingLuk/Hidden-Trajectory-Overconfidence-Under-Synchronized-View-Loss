"""Replay the frozen F31 training recipe on the existing held-out ULISS S2 pairs."""
import argparse
import json
from pathlib import Path

import torch

from scripts.pmsd_native_sequence_pilot import (ARCHIVE, README, EXPECTED, SEEDS,
    evaluate, model_fit, setup, sha, take_uliss, windows)
from scripts.pmsd_tampere_reference_reveal import read
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","uliss","archive","readme"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README
    e={}
    s=preflight(a.vienna,e)
    fit=read("results/pmsd_three_arm_fit.json")
    assert s==fit["source"]
    holds=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    src={n:windows(setup(a.vienna,n),holds["vienna_r16"]["archived_support"][n]) for n in EXPECTED}
    cal=take_uliss(a.uliss,(2,3),holds,"S1")
    test=take_uliss(a.uliss,(4,5,6),holds,"S2")
    assert sum(map(len,cal.values()))==9
    assert sum(map(len,test.values()))==26
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    t=fit_inputs(src,e)
    results={}
    for seed in SEEDS:
        results[seed]={}
        for arch in ("transformer","bigru"):
            m=model_fit(arch,"full",seed,*t)
            expect=fit["results"][str(seed)][arch]
            h=state_digest(m)
            assert h==expect["new_state_sha256"]
            z=evaluate(cal,test,m,"full")
            assert z["calibration"]["adjustment"]==expect["new_S1_pad_m"]
            results[seed][arch]={"state_sha256":h,"scores":z}
    print(json.dumps({"scope":"Fixed F31 source model and calibration on archived ULISS S2 continuous pairs",
        "windows_by_S2_pass":{k:len(v) for k,v in test.items()},"metric_order":fit["metric_order"],"results":results},
        separators=(",",":"),allow_nan=False))

if __name__=="__main__":
    main()
