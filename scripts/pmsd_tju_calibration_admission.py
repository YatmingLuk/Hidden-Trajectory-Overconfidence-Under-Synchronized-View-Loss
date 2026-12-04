from pathlib import Path
from collections import Counter
from pmsd.design import Grid, block, offsets
from pmsd.tampere import brackets
from scripts.vienna_score import cells, nearest, NS
from pickletools import genops
import json
import h5py
import numpy as np
import yaml

# Inspect only the string payload and memo indices; never unpickle/execute a callable.
def string_array(data,nrow,ncol):
    memo=[]
    val=None
    payload=False
    state="prefix"
    out=[]
    for op,arg,pos in genops(data):
        op=op.name
        if state=="suffix":
            assert op in {"BUILD","STOP","MEMOIZE","FRAME"},op
            if op=="STOP": state="finished"
            continue
        if op in {"FRAME","PROTO","MARK","APPENDS"}:
            continue
        if op=="MEMOIZE":
            memo.append(val)
            continue
        if op=="EMPTY_LIST":
            assert not payload
            payload=True; val=None; continue
        if op in {"SHORT_BINUNICODE","BINUNICODE","BINUNICODE8"}:
            val=arg
        elif op in {"BINGET","LONG_BINGET"}:
            val=memo[arg]
        elif op=="TUPLE" and payload:
            state="suffix"; continue
        elif not payload:
            val=None; continue
        elif op=="NONE":
            val=None
        else:
            raise ValueError(op)
        if payload:
            assert isinstance(val,str) or val is None
            out.append(val)
    assert state=="finished" and len(out)==nrow*ncol
    return np.asarray(out,dtype=object).reshape(nrow,ncol)

def columns(g):
    n=len(g["axis1"])
    out={}
    for k in range(3):
        keys=[x.decode() for x in g[f"block{k}_items"][...]]
        b=g[f"block{k}_values"]
        if b.dtype.kind in 'iuf':
            a=b[...]
        else:
            assert b.shape==(1,)
            a=string_array(b[0].tobytes(),n,len(keys))
        assert a.shape==(n,len(keys))
        for key,col in zip(keys,a.T):
            out[key]=col
    assert set(out)=={x.decode() for x in g["axis0"][...]}
    return out

def panel(path):
    with h5py.File(path,"r") as h:
        out={k:columns(h[k]) for k in ("acc","fix","gngga")}
    for k,g in out.items():
        assert set(g["Source"])<={"Sensor","Inter","Exter",None},(k,Counter(g["Source"]))
    return out

def quant(x):
    return None if not len(x) else np.quantile(x,[0,.5,.95,1]).tolist()

def support(p):
    def rows(name,values,quality=None):
        z=p[name]
        keep=(z["Source"]=="Sensor")&np.isfinite(z["utcTimeMillis"])
        keep&=np.isfinite(values).all(1)
        if quality is not None:
            keep&=z["Quality"]==quality
        return np.rint(z["utcTimeMillis"][keep]*1e6).astype(np.int64), values[keep]
    gp,g=rows("fix",np.stack([p["fix"]["Pos"+i] for i in ("E","N")],axis=-1))
    ap,a=rows("acc",np.stack([p["acc"]["UAcc"+i] for i in "XYZ"],axis=-1))
    rp,r=rows("gngga",np.stack([p["gngga"]["Pos"+i] for i in ("E","N")],axis=-1))
    q=p["gngga"]["Quality"][p["gngga"]["Source"]=="Sensor"]
    assert len(q)==len(rp)
    n=Counter()
    hi=min(int(gp[-1]),int(rp[-1]))
    low=max(int(gp[0]),int(rp[0]))
    for s in range((low//NS+31)*NS,hi-24*NS+1,24*NS):
        n["attempted"]+=1
        grid=Grid(s,s+24*NS,NS)
        tt=s+12*NS
        zz=brackets(rp,tt,1_250_000_000)
        if zz is None or any(q[k]!=4 for k in zz):
            n["missing_qualified_reference"]+=1
            continue
        i,j=(nearest(gp,u) for u in (s,s+24*NS))
        if i is None or j is None or np.linalg.norm(g[i]-g[j])<2:
            n["phone_endpoint_unavailable_or_short"]+=1
            continue
        # F11 requires initially observed scoring cell in both views.
        aa=cells(gp,g,grid); bb=cells(ap,a,grid)
        if not len(aa[grid.q]) or not len(bb[grid.q]):
            n["naturally_missing_target_view"]+=1
            continue
        w=block(grid,10)
        moves=offsets(grid,w,{k:[()]*len(v) for k,v in bb.items()})
        if not moves:
            n["no_matched_positive_exchange"]+=1
            continue
        n["at_least_one_signed_offset"]+=1
        n["matched_both_signs"]+=int(any(k<0 for k in moves) and any(k>0 for k in moves))
    return dict({"attempted":0,"at_least_one_signed_offset":0,"matched_both_signs":0},**dict(n))
def inspect(path):
    p=panel(path)
    row={}
    for k,g in p.items():
        si=g['Source']=='Sensor'
        raw=g['utcTimeMillis'][si]
        row[k]={"source_counts":dict(Counter(g['Source'])),
                "sensor_utc_delta_ms":quant(np.diff(raw)),
                "sensor_utc_minus_grid_ms":quant(raw-g['timestamp'][si])}
        if k=='acc':
            row[k]['sensor_finite_uncal_xyz']=int(np.isfinite(np.stack([g['UAcc'+c][si] for c in 'XYZ'])).all(0).sum())
        if k=='gngga':
            row[k]['sensor_quality']=dict(Counter(str(float(x)) for x in g['Quality'][si]))
            row[k]['interpolated_fractional_quality_rows']=int(((~si)&(g['Quality']%1!=0)).sum())
    row["matched_support_screen"]=support(p)
    return row

def counts(root):
    train,test=[[tuple(l.split(",",1)) for l in (root/(n+".txt")).read_text().splitlines() if ',' in l] for n in ("train","test")]
    a,b=[{x[1].strip() for x in g if x[1].strip()} for g in (train,test)]
    assert len({x[0] for x in train+test})==len(train+test)
    return {"train_records":len(train),"test_records":len(test),
        "labelled_participant_tags_union":len(a|b),"participant_tag_overlap_train_test":len(a&b)}
if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,required=True)
    root=ap.parse_args().root
    fs=sorted(root.glob("*/*/data.h5"))
    tags=[yaml.safe_load(x.with_name("info.yaml").read_text()).get('people') for x in fs]
    j={"manifest_counts":counts(root),"sample_distinct_participant_tags":len({t for t in tags if t}),"sample_missing_tag_count":sum(not t for t in tags),
       "sample":{f.parent.parent.name+"/"+f.parent.name:inspect(f) for f in fs}}
    print(json.dumps(j,indent=2,allow_nan=False))
