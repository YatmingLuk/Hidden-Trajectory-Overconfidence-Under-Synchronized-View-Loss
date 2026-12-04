"""Five seeded schedules for the S5 sparse comparator; F29's rank remains primary."""
import argparse
import json
from pathlib import Path

import torch

from scripts.pmsd_tampere_sparse_arm import build, score, read, require_members
from scripts.pmsd_native_sequence_pilot import EXPECTED, SEEDS, model_fit, setup, training, windows
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import S3,S4,audit

DRAWS=range(5)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","tampere"):
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    ar=read("results/pmsd_tampere_shared_support.json")
    require_members(args.tampere,"f11_manifest.json",ar["manifest"]["member_checks"])
    require_members(args.vienna,"r16_manifest.json",
        read("results/round16_vienna_score.json")["extraction"]["member_checks"])
    bases=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]
    d={n:setup(args.vienna,n) for n in EXPECTED}
    assert all(v[-1]["pass"] for v in d.values())
    src={n:windows(v,bases["archived_support"][n]) for n,v in d.items()}
    assert sum(map(len,src.values()))==28
    frozen=read("results/pmsd_tampere_sequence_replay.json")
    primary=read("results/pmsd_tampere_sparse_arm.json")
    panels={}
    for walk in (S3,S4):
        panels[walk]={d:{i:[] for i in DRAWS} for d in ("pixel","oneplus")}
        def hook(grid,ms,devices,r,rp,qual):
            for device,panel in ms.items():
                for i in DRAWS:
                    ex,why=build(grid,panel,walk,device,draw_index=i)
                    assert why is None
                    panels[walk][device][i].append(ex)
        assert audit(args.tampere,walk,collect_reveal_hook=hook)==ar["walks"][walk]
        for d,by in panels[walk].items():
            assert all(len(rs)==primary["support"][walk][d]["eligible"] for rs in by.values())
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    tr=training(src)
    out={}
    for seed in SEEDS:
        out[seed]={}
        for arch in ("transformer","bigru"):
            m=model_fit(arch,"full",seed,*tr)
            fx=frozen["results"][str(seed)][arch]["full"]
            assert state_digest(m)==fx["regenerated_state_sha256"]
            pad=fx["unchanged_ULISS_S1_pad_m"]
            run={s:{d:{i:score(m,v,pad) for i,v in by_draw.items()} for d,by_draw in by.items()}
                 for s,by in panels.items()}
            for s,by in run.items():
                for d,db in by.items():
                    assert db[0]==primary["results"][str(seed)][arch][s][d]
            out[seed][arch]=run
    print(json.dumps({"scope":"S5 seed sensitivity on identical real windows and frozen predictors; draw 0 is F29",
                      "draw_ids":list(DRAWS),"metric_order":primary["metric_order"],
                      "support":primary["support"],"results":out},separators=(",",":"),allow_nan=False))

if __name__=="__main__":
    main()
