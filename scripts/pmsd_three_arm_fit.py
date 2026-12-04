"""Source-only three-arm training policy vs frozen original continuous-arm policy."""
import argparse
import json
from pathlib import Path
import numpy as np
import torch
from pmsd.decision_kernel import calibration
from scripts.pmsd_native_sequence_pilot import (EXPECTED,INPUT_SCALE,SEEDS,ARCHIVE,README,
    batch_predict,model_fit,setup,sha,take_uliss,training,windows)
from scripts.pmsd_real_neural_pilot import score as continuous_score
from scripts.pmsd_tampere_reference_reveal import read,require_members
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_tampere_shared_support import S3,S4,audit
from scripts.pmsd_tampere_sparse_arm import build,score as sparse_score
from scripts.pmsd_vienna_sparse_fit_support import preflight

def fit_inputs(source,extra):
    x,y,w=training(source)
    sx,sy,sw=[],[],[]
    for rig,rows in extra.items():
        assert len(rows)==len(source[rig])
        for z,t in rows:
            sx.append(z/INPUT_SCALE); sy.append(t/5)
            sw.append(1/(3*len(source)*len(rows)))
    q=torch.cat((w*2/3,torch.tensor(sw,dtype=w.dtype)))
    assert abs(float(q.sum())-1)<1e-6
    return (torch.cat((x,torch.tensor(np.stack(sx),dtype=x.dtype))),
            torch.cat((y,torch.tensor(sy,dtype=y.dtype))),q)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("vienna","tampere","uliss","archive","readme"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README
    extra={}
    support=preflight(a.vienna,extra)
    ar=read("results/pmsd_tampere_shared_support.json")
    require_members(a.tampere,"f11_manifest.json",ar["manifest"]["member_checks"])
    archived=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    src={n:windows(setup(a.vienna,n),archived["vienna_r16"]["archived_support"][n]) for n in EXPECTED}
    cal=take_uliss(a.uliss,(2,3),archived,"S1")
    assert sum(map(len,src.values()))==28 and sum(map(len,cal.values()))==9
    src_train=fit_inputs(src,extra)
    old_cont=read("results/pmsd_tampere_sequence_replay.json")
    old_sparse=read("results/pmsd_tampere_sparse_arm.json")
    panels={}
    for s in (S3,S4):
        fixed={}
        sp={k:[] for k in ("pixel","oneplus")}
        def hook(grid,qd,*_):
            for dev,pn in qd.items():
                z,why=build(grid,pn,s,dev)
                assert why is None
                sp[dev].append(z)
        assert audit(a.tampere,s,collect_fixed=fixed,collect_reveal_hook=hook)==ar["walks"][s]
        panels[s]={k:(fixed[k],sp[k]) for k in fixed}
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    out={}
    for seed in SEEDS:
        out[seed]={}
        for arch in ("transformer","bigru"):
            model=model_fit(arch,"full",seed,*src_train)
            calib=batch_predict(model,sum(cal.values(),[]),"full")
            pad=calibration([(y,z[0],{k:v for k,v in z.items() if k}) for z,y in calib])["adjustment"]
            by={}
            for s,pan in panels.items():
                by[s]={}
                for dev,(co,sp) in pan.items():
                    q=batch_predict(model,co,"full")
                    old=old_cont["results"][str(seed)][arch]["full"]["tampere"][s][dev]
                    oldsp=old_sparse["results"][str(seed)][arch][s][dev]
                    new={"raw":continuous_score(q,0),"padded":continuous_score(q,pad)}
                    sparse=sparse_score(model,sp,pad)
                    by[s][dev]={"continuous":new,"sparse":sparse,
                       "new_minus_old_by_continuous_score":{
                        tag:{side:{arm:(np.asarray(cell[arm])-old[tag][side][arm]).tolist()
                              for arm in ("sync","shifted","delta")} for side,cell in st.items()}
                        for tag,st in new.items()},
                       "new_minus_old_by_sparse_score":{
                        stage:{arm:(np.asarray(z[arm])-oldsp[stage][arm]).tolist()
                               for arm in ("sync","sparse","sync_minus_sparse")} for stage,z in sparse.items()}}
            out[seed][arch]={"new_state_sha256":state_digest(model),"new_S1_pad_m":pad,"by_panel":by}
    print(json.dumps({"scope":"Source-only training-policy comparison on the existing Tampere holdout",
                       "source":support,"weights":{"sync":1/3,"each_sign":1/6,"sparse":1/3},
                       "metric_order":old_cont["metric_order"],"results":out},separators=(",",":"),allow_nan=False))

if __name__=="__main__":
    main()
