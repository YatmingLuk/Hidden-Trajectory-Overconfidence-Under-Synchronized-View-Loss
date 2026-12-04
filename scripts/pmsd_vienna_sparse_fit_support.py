"""Test S5 sparse mask feasibility in the original F26 Vienna fit windows only."""
import argparse
import json
from pathlib import Path
import numpy as np

from pmsd.design import Grid, block, offsets
from scripts.pmsd_real_neural_pilot import EXPECTED, NS, cells, nearest, setup, target, windows
from scripts.pmsd_tampere_reference_reveal import require_members, read
from scripts.pmsd_tampere_sparse_arm import build

def preflight(root, collect=None):
    frozen=read("results/round16_vienna_score.json")["extraction"]["member_checks"]
    require_members(root,"r16_manifest.json",frozen)
    support=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    out={}
    for key in EXPECTED:
        d=setup(root,key)
        assert d[-1]["pass"]
        expected=windows(d,support[key])
        g,a,r,pe,re,acc,eligible,dual,_,_=d
        n,matched,why,tgt=0,0,{},0
        for s in sorted(eligible):
            grid=Grid(s,s+24*NS,NS)
            i,j=(nearest(g,int(t)) for t in (s,s+24*NS))
            if i is None or j is None:
                continue
            chord=pe[j]-pe[i]
            length=float(np.linalg.norm(chord))
            if length<2:
                continue
            u=chord/length
            A=cells(g,(pe-pe[i])@u-(g-s)/(24*NS)*length,grid)
            B=cells(a,acc,grid)
            W=block(grid,10)
            k=offsets(grid,W,{k:[()]*len(v) for k,v in B.items()})
            if not any(-i in k for i in k):
                continue
            y=target(r,re,s+12*NS,pe[i],u)-length/2
            old,q=expected[n]
            n+=1
            assert s in dual and abs(y-q)<1e-12
            tgt+=int(not len(A[grid.q]) or not len(B[grid.q]))
            result,err=build(grid,(A,B,None,W,u,y),"Vienna",str(key))
            if result is None:
                why[err]=why.get(err,0)+1
                continue
            assert np.array_equal(old[0],result[0])
            matched+=1
            if collect is not None:
                collect.setdefault(key,[]).append((result[1],float(y)))
        assert n==len(expected)
        out[key]={"F26_fit_windows":n,"with_exact_sparse_mask":matched,
                  "originally_empty_target_view":tgt,"unavailable":why}
    return {"scope":"Vienna source-only native S5 support; no held-out scores or fitting","results":out}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vienna",type=Path,required=True)
    print(json.dumps(preflight(p.parse_args().vienna),indent=2))
