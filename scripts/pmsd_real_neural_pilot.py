"""Run the F09 real-record neural pilot. Only aggregate outputs leave the workspace."""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from pmsd.decision_kernel import calibration
from pmsd.design import Grid, block, budget, offsets, paired_score, payload
from scripts.pmsd_interval_attribution import attribution
from scripts.uliss_external_score import ARCHIVE, README, cohorts, prepare
from scripts.uliss_moving_score import moving_align
from scripts.vienna_score import EXPECTED, METRICS, NS, cells, nearest, setup, target

VARIANTS = ("full","mask_only","a_only")
TAU = np.array([.05,.5,.95])
INPUT_SCALE = np.array([5.,3.,1.,1.])


def windows(data, expected):
    g,a,r,pe,re,acc,eligible,dual,_,_=data
    out=[]
    for s in sorted(eligible):
        i,j=(nearest(g,int(t)) for t in (s,s+24*NS))
        if i is None or j is None:
            continue
        grid=Grid(s,s+24*NS,NS)
        origin=pe[i]
        chord=pe[j]-origin
        length=np.linalg.norm(chord)
        if length<2:
            continue
        u=chord/length
        av=cells(g,(pe-origin)@u-(g-s)/(24*NS)*length,grid)
        bv=cells(a,acc,grid)
        W=block(grid,10)
        os=offsets(grid,W,{j:[()]*len(v) for j,v in bv.items()})
        pairs={k:os[k][0] for k in sorted(os) if -k in os}
        if not pairs:
            continue
        if s not in dual:
            raise ValueError("missing archived dual sign")
        def embed(aa,bb,V):
            A={j:[] if j in W else [(float(x),) for x in aa[j]] for j in grid.domain}
            B={j:[] if j in V or not len(bb[j]) else
                 [(float(np.std(np.linalg.norm(bb[j],axis=1))),)] for j in grid.domain}
            return np.asarray(payload(grid,A,B,W,V,1,1))[:,:4]
        x={}
        for k,V in {0:W,**pairs}.items():
            assert budget(bv,W)==budget(bv,V) and grid.q in V
            clean=embed(av,bv,V)
            dirty=embed({j:v+1e6 if j in W else v for j,v in av.items()},
                        {j:v*-1e4+1e6 if j in V else v for j,v in bv.items()},V)
            assert np.array_equal(clean,dirty) and clean.shape==(22,4)
            if k!=0:
                np.testing.assert_equal(clean[:,[0,2]],x[0][:,[0,2]])
            x[k]=clean
        y=target(r,re,s+12*NS,origin,u)-length/2
        out.append((x,float(y)))
    if (len(out),sum(len(x)-1 for x,y in out))!=(
            expected["scored"],expected["offsets_passed_controls"]):
        raise ValueError("archived support changed")
    return out


def transform(x,v):
    q=x.copy()/INPUT_SCALE
    if v!="full":
        q[:,1]=0
    if v=="a_only":
        q[:,3]=0
    return q.ravel()


def train(rows, variant):
    inputs=[]; labels=[]; weights=[]
    for batch in rows.values():
        for x,y in batch:
            t=1/(len(rows)*len(batch))
            for k,xx in x.items():
                inputs.append(transform(xx,variant))
                labels.append(y/5)
                weights.append(t/2 if not k else t/4/sum(k*j>0 for j in x))
    X=np.stack(inputs); Y=np.asarray(labels)[:,None]; W=np.asarray(weights)[:,None]
    np.testing.assert_allclose(W.sum(),1,rtol=0,atol=1e-12)
    rng=np.random.default_rng(1729)
    p=[rng.normal(size=(X.shape[1],8))/np.sqrt(X.shape[1]),np.zeros(8),
       rng.normal(size=(8,3))/np.sqrt(8),np.zeros(3)]
    m=[np.zeros_like(a) for a in p]; v=[np.zeros_like(a) for a in p]
    for i in range(1,601):
        h=np.tanh(X@p[0]+p[1])
        pred=h@p[2]+p[3]
        err=Y-pred
        delta=np.where(err>0,-TAU,np.where(err<0,1-TAU,0))*W/3
        back=(delta@p[2].T)*(1-h*h)
        grad=[X.T@back+.001*p[0],back.sum(axis=0),
              h.T@delta+.001*p[2],delta.sum(axis=0)]
        for j,d in enumerate(grad):
            m[j]=.9*m[j]+.1*d
            v[j]=.999*v[j]+.001*d*d
            p[j]-=.01*(m[j]/(1-.9**i))/(np.sqrt(v[j]/(1-.999**i))+1e-8)
    err=Y-(np.tanh(X@p[0]+p[1])@p[2]+p[3])
    return dict(parameters=[a.tolist() for a in p],
                training_pinball_m=float(5*np.sum(W*np.maximum(TAU*err,(TAU-1)*err))/3))


def predict(batch, v, params):
    a,b,c,d=(np.asarray(t) for t in params)
    out=[]
    for x,y in batch:
        keys=list(x)
        X=np.stack([transform(x[k],v) for k in keys])
        q=np.sort(5*(np.tanh(X@a+b)@c+d),axis=-1)
        pred={k:tuple(z) for k,z in zip(keys,q)}
        if v=="a_only" and any(z!=pred[0] for z in pred.values()):
            raise ValueError("A-only is not invariant")
        out.append((pred,y))
    return out


def padded(p,a):
    return p[0]-a,p[1],p[2]+a


def score(batch,pad,attr=False):
    results={}
    for tag,s in (("earlier",-1),("later",1)):
        arms=[]
        extras=[]
        for p,y in batch:
            q={k:padded(v,pad) for k,v in p.items()}
            a0=paired_score(q[0],y)
            a1=np.mean([paired_score(z,y) for k,z in q.items() if k*s>0],axis=0)
            arms.append([a0,a1])
            if attr:
                scr,_=attribution(q[0],{k:v for k,v in q.items() if k},{0:y})[0]
                extras.append(scr[0 if s==-1 else 1])
        a,b=np.mean(arms,axis=0)
        d=a-b
        cross=float(a[1]*b[2]-b[1]*a[2])
        ans=dict(n=len(batch),sync=a.tolist(),shifted=b.tolist(),delta=d.tolist(),
                 cross_product_m2=cross,raw_joint_directions=bool(d[0]<0<d[2] and cross<0))
        if attr:
            v=np.mean(extras,axis=0)
            np.testing.assert_allclose(v[0],d[[0,3]],atol=1e-10,rtol=1e-10)
            ans["attribution_coverage_interval_score"]=v.tolist()
        results[tag]=ans
    return results


def take_uliss(root, ids, support, expect_person):
    out={}
    for n in ids:
        person,key=cohorts(n)
        assert person==expect_person
        kw=dict(align=moving_align,guard_early=True) if n!=6 else {}
        frame,d=prepare(root,n,**kw)
        assert frame["gate"]=="pass"
        out[key]=windows(d,support["uliss_r17" if n==6 else "uliss_r18"]["archived_support"][key])
    return out


def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("uliss","archive","readme","vienna","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    for path,sha in ((a.archive,ARCHIVE),(a.readme,README)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
            raise ValueError("ULISS source SHA-256 mismatch")
    frozen=json.loads(Path("results/round16_vienna_score.json").read_text())["extraction"]["member_checks"]
    if json.loads((a.vienna/"r16_manifest.json").read_text())["member_checks"]!=frozen:
        raise ValueError("Vienna source extraction mismatch")
    support=json.loads(Path("results/pmsd_mirrored_real_scores.json").read_text())["symmetric_offsets_only"]["cohorts"]
    src={}
    for n in EXPECTED:
        d=setup(a.vienna,n)
        assert d[-1]["pass"]
        src[n]=windows(d,support["vienna_r16"]["archived_support"][n])
    models={v:train(src,v) for v in VARIANTS}
    weight_sha=dump(a.out/"weights.json",models)
    cal=take_uliss(a.uliss,(2,3),support,"S1")
    pad={}
    for v in VARIANTS:
        q=predict([x for rows in cal.values() for x in rows],v,models[v]["parameters"])
        pad[v]=calibration([(y,p[0],{k:z for k,z in p.items() if k}) for p,y in q])
    pad_sha=dump(a.out/"calibration.json",pad)
    test=take_uliss(a.uliss,(6,4,5),support,"S2")
    groups={"all":sum(test.values(),[]),"static":test["TEST_06"],"moving":test["TEST_04"]+test["TEST_05"]}
    results={}
    for v in VARIANTS:
        results[v]={}
        for g,rows in groups.items():
            q=predict(rows,v,models[v]["parameters"])
            results[v][g]={"raw":score(q,0), "adjusted":score(q,pad[v]["adjustment"],v=="full")}
    contrasts={}
    for g in groups:
        contrasts[g]={}
        for tag in ("earlier","later"):
            contrasts[g][tag]={stage:(np.array(results["full"][g][stage][tag]["delta"])
                                   -results["mask_only"][g][stage][tag]["delta"]).tolist()
                                  for stage in ("raw","adjusted")}
    dump(a.out/"scores.json",dict(scope="Small descriptive physical non-transfer neural pilot, not S9",
          metric_order=METRICS,counts={"source_fit":{k:len(v) for k,v in src.items()},
          "calibration_S1":{k:len(v) for k,v in cal.items()},"test_S2":{k:len(v) for k,v in test.items()}},
          frozen_weight_sha256=weight_sha,calibration_sha256=pad_sha,calibration=pad,
          training_pinball_m={v:x["training_pinball_m"] for v,x in models.items()},
          results=results,delta_full_minus_mask_only=contrasts))


if __name__=="__main__":
    main()

