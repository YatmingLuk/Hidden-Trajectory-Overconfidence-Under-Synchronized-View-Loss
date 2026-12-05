"""F47: reload only named calibration windows, verify frozen models and original pads."""
import argparse, csv, hashlib, json, zipfile
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import torch

from pmsd.decision_kernel import nonconf, quantile
from pmsd.design import Grid
from pmsd.tampere import NS, brackets, xy
from scripts.pmsd_native_sequence_pilot import (ARCHIVE, README, EXPECTED, SEEDS,
    batch_predict, model_fit, setup, sha, take_uliss, training, windows)
from scripts.pmsd_pedroam_calibration_support import phone, ref
from scripts.pmsd_tampere_shared_support import device_panel, embed
from scripts.pmsd_tampere_reference_reveal import read
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

def data_windows(path, p, frozen, n):
    with zipfile.ZipFile(path) as z:
        gn, = [k for k in frozen if "/gnsslogger/" in k]
        motion, = [k for k in frozen if "/sensorlogger/" in k]
        refpath, = [k for k in frozen if k.startswith("reference/")]
        assert all(p in k.split("/") for k in (gn,motion,refpath))
        for k, v in frozen.items():
            assert z.getinfo(k).file_size==v["bytes"]
            assert hashlib.file_digest(z.open(k),"sha256").hexdigest()==v["sha256"]
        g, raw, a, acc, _ = phone(z,gn,motion)
        rt, rm, _ = ref(z,refpath)
    q0=rm[0]; pe, rp=xy(raw,q0), xy(rm,q0)
    panel=(g,pe,a,acc,0.)
    lo=max(g[0],a[0],rt[0]); hi=min(g[-1],a[-1],rt[-1])
    rows=[]
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        grid=Grid(s,s+24*NS,NS); mid=s+12*NS
        z=brackets(rt,mid,1_250_000_000)
        if z is None: continue
        i,j=z
        r=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((mid-rt[i])/(rt[j]-rt[i]))
        zz,_=device_panel(panel,grid,r)
        if zz is None: continue
        A,B,sh,w,_,y=zz
        k=[i for i in sh if -i in sh]
        if not k: continue
        rows.append(({0:embed(grid,A,B,w,w)[:,:4],**{i:embed(grid,A,B,w,sh[i])[:,:4] for i in k}},y))
    assert len(rows)==n, (p,len(rows),n)
    return rows

def points(scored):
    d=[]
    for z,y in scored:
        for sign in (-1,1):
            km=[k for k in z if k*sign>0]
            assert km
            d.append((nonconf(z[0],y),F(1,2)))
            d.extend((nonconf(z[k],y),F(1,2*len(km))) for k in km)
    total=sum(w for x,w in d)
    return [(x,w/total) for x,w in d]

def q(blocks):
    assert all(sum(w for x,w in d)==1 for d in blocks)
    return quantile(((x,w/len(blocks)) for d in blocks for x,w in d),F(9,10))

def cdf(d,t):
    return tuple(sum((w for x,w in d if x<t or (inc and x==t)),F(0)) for inc in (False,True))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("data","p04","p01","p01-audit"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d=a.data
    assert sha(d/"uliss.7z")==ARCHIVE and sha(d/"uliss-readme.txt")==README
    v=d/"vienna"; e={}
    three=read("results/pmsd_three_arm_fit.json")
    assert preflight(v,e)==three["source"]
    support=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
    src={n:windows(setup(v,n),support["vienna_r16"]["archived_support"][n]) for n in EXPECTED}
    s1=take_uliss(d/"uliss-s1",(2,3),support,"S1")
    assert {k:len(x) for k,x in s1.items()}=={"TEST_02":2,"TEST_03":7}
    p04=data_windows(a.p04,"P04",read("results/pmsd_pedroam_calibration_support.json")["P04"]["members"],12)
    audit_p01=read(a.p01_audit)
    p01=data_windows(a.p01,"P01",audit_p01.get("p01",audit_p01)["members"],23)
    expected={}
    with (d/"f37_grouped.csv").open(newline="") as fp:
        for row in csv.DictReader(fp):
            key=(int(row["seed"]),row["architecture"],row["recipe"])
            old,new=tuple(float(row[x]) for x in ("original_S1_pad_m","equal_block_extended_pad_m"))
            assert expected.setdefault(key,(old,new))==(old,new)
    assert len(expected)==12
    states=read("results/pmsd_tampere_sequence_replay.json")["results"]
    torch.set_num_threads(2); torch.use_deterministic_algorithms(True)
    plan={"continuous_only":training(src),"three_arm":fit_inputs(src,e)}
    out=[]
    for seed in SEEDS:
        for arch in ("transformer","bigru"):
            for recipe,fit in plan.items():
                key=(seed,arch,recipe)
                m=model_fit(arch,"full",seed,*fit)
                expected_sha=(states[str(seed)][arch]["full"]["regenerated_state_sha256"] if recipe=="continuous_only"
                          else three["results"][str(seed)][arch]["new_state_sha256"])
                assert state_digest(m)==expected_sha, key
                blocks=[points(batch_predict(m,rs,"full")) for rs in (sum(s1.values(),[]),p04,p01)]
                old=q(blocks[:1]); prior=q(blocks[:2]); curr=q(blocks)
                frozen_s1=(states[str(seed)][arch]["full"]["unchanged_ULISS_S1_pad_m"] if recipe=="continuous_only"
                           else three["results"][str(seed)][arch]["new_S1_pad_m"])
                assert old==frozen_s1, (key,old,frozen_s1)
                assert max(abs(old-expected[key][0]),abs(prior-expected[key][1]))<=1e-12, (key,old,prior,expected[key])
                c=[cdf(z,old) for z in blocks]
                assert c[0]==(F(8,9),F(11,12)) and c[1][0]==F(11,12), (key,c)
                mix=tuple(sum(t)/3 for t in zip(*c))
                relation="lower" if mix[0]>=F(9,10) else ("equal" if mix[1]>=F(9,10) else "higher")
                assert relation==("lower" if curr<old else "equal" if curr==old else "higher")
                print(key, old, prior,curr,relation,flush=True)
                def describe(t): return {"strict_lt":str(t[0]),"inclusive_le":str(t[1])}
                out.append(dict(seed=int(seed),architecture=arch,recipe=recipe,state_sha256=expected_sha,
                                s1_pad_m=old,s1_p04_pad_m=expected[key][1],prior_roundoff_abs_m=abs(prior-expected[key][1]),s1_library_csv_roundoff_abs_m=abs(old-expected[key][0]),three_group_pad_m=curr,
                                relation_to_s1=relation,
                                mass_at_old_pad={k:describe(x) for k,x in zip(("S1","P04","P01","mixture"),[*c,mix])}))
    assert len(out)==12
    tmp=d/"F47_three_block_calibration.json.tmp"
    tmp.write_text(json.dumps(dict(scope="Internal calibration only. No test scored.", windows={"S1":9,"P04":12,"P01":23},results=out),indent=2,allow_nan=False)+"\n")
    tmp.replace(d/"F47_three_block_calibration.json")

if __name__=="__main__":
    main()
