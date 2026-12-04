"""Archived Vienna -> ULISS frozen Transformer/BiGRU feasibility score."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import torch

from pmsd.decision_kernel import calibration
from scripts.pmsd_real_neural_pilot import (ARCHIVE, README, EXPECTED, INPUT_SCALE,
    setup, take_uliss, windows, score)
from scripts.pmsd_sequence_architecture_pilot import SequenceModel, SEEDS, TAU

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def training(src):
    x,y,w=[],[],[]
    for rows in src.values():
        for xs,truth in rows:
            group_weight=1/(len(src)*len(rows))
            for k,xx in xs.items():
                x.append(xx/INPUT_SCALE)
                y.append(truth/5)
                w.append(group_weight*(.5 if not k else .25/sum(j*k>0 for j in xs)))
    assert abs(sum(w)-1)<1e-12
    return (torch.tensor(np.asarray(x),dtype=torch.float32),
            torch.tensor(y,dtype=torch.float32),torch.tensor(w,dtype=torch.float32))

def adapt_input(xx,variant):
    if variant=="a_only":
        xx=xx.clone()
        xx[:,:,[1,3]]=0
    return xx

def model_fit(arch,variant,seed,x,y,w):
    torch.manual_seed(seed+101)
    m=SequenceModel(arch)
    opt=torch.optim.AdamW(m.parameters(),lr=.002,weight_decay=.0001)
    x=adapt_input(x,variant)
    for _ in range(80):
        delta=y[:,None]-m(x)
        loss=(torch.maximum(TAU*delta,(TAU-1)*delta).mean(-1)*w).sum()
        opt.zero_grad()
        loss.backward()
        opt.step()
    m.eval()
    return m

def batch_predict(model,rows,variant):
    out=[]
    for xs,y in rows:
        keys=sorted(xs)
        with torch.no_grad():
            x=torch.tensor(np.stack([xs[k]/INPUT_SCALE for k in keys]),dtype=torch.float32)
            if variant=="a_only":
                ax=adapt_input(x,variant)
                if not torch.equal(ax,ax[0].expand_as(ax)):
                    raise ValueError("non-invariant A-only payload")
                q=model(ax[:1]).sort(-1).values.expand(len(keys),-1).numpy()*5
            else:
                q=model(x).sort(-1).values.numpy()*5
        out.append((dict(zip(keys,q.tolist(),strict=True)),y))
    return out

def evaluate(cal,test,model=None,variant="full"):
    def pre(rows):
        if model is None:
            return [({k:[0.,0.,0.] for k in x},y) for x,y in rows]
        return batch_predict(model,rows,variant)
    q=pre(sum(cal.values(),[]))
    p=calibration([(y,z[0],{k:v for k,v in z.items() if k}) for z,y in q])
    tests={k:pre(v) for k,v in test.items()}
    tests["all_windows"]=pre(sum(test.values(),[]))
    result={k:{"raw":score(v,0),"padded":score(v,p["adjustment"])} for k,v in tests.items()}
    for group in result.values():
        for tag in ("raw","padded"):
            for side in ("earlier","later"):
                a=group[tag][side]
                a["nominal_gaps"]=[a[k][0]-.9 for k in ("sync","shifted")]
                if variant in ("a_only","endpoint") and max(abs(z) for z in a["delta"])>1e-12:
                    raise ValueError("control changed after a B-mask shift")
    return {"calibration":p,"test":result}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("uliss","archive","readme","vienna"):
        p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README
    record=json.loads(Path("results/round16_vienna_score.json").read_text())["extraction"]["member_checks"]
    assert json.loads((a.vienna/"r16_manifest.json").read_text())["member_checks"]==record
    for m in record:
        assert sha(a.vienna/m["path"])==m["sha256"]
    support=json.loads(Path("results/pmsd_mirrored_real_scores.json").read_text())["symmetric_offsets_only"]["cohorts"]
    source_inputs={n:setup(a.vienna,n) for n in EXPECTED}
    assert all(d[-1]["pass"] for d in source_inputs.values())
    src={n:windows(d,support["vienna_r16"]["archived_support"][n]) for n,d in source_inputs.items()}
    cal=take_uliss(a.uliss,(2,3),support,"S1")
    test=take_uliss(a.uliss,(4,5,6),support,"S2")
    assert tuple(map(lambda g:sum(map(len,g.values())),(src,cal,test)))==(28,9,26)
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    t=training(src)
    out={}
    for seed in SEEDS:
        out[seed]={}
        for arch in ("transformer","bigru"):
            out[seed][arch]={}
            for variant in ("full","a_only"):
                model=model_fit(arch,variant,seed,*t)
                out[seed][arch][variant]=evaluate(cal,test,model,variant)
    print(json.dumps({"scope":"Descriptive known archived real-walk pilot; no prospective inference or metro",
                      "torch":torch.__version__, "fit_steps":80,
                      "windows_by_split":{k:{g:len(rows) for g,rows in v.items()} for k,v in
                        (("Vienna_train",src),("ULISS_S1_cal",cal),("ULISS_S2_test",test))},
                      "metric_order":["coverage","width_m","absolute_error_of_predictive_median_m","90pct_interval_score_m"],
                      "endpoint_linear":evaluate(cal,test,variant="endpoint"),"results":out},
                      separators=(",",":"),allow_nan=False))
if __name__=="__main__":
    main()
