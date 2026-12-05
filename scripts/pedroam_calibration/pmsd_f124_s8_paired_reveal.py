"""F124: S8-like source-versus-phone reveal at matched times on the F122 window lock."""
import argparse,csv,hashlib,json,zipfile
from collections import Counter
from decimal import Decimal
from pathlib import Path
import numpy as np
from pmsd.design import Grid
from pmsd.tampere import NS,brackets
from scripts.pmsd_pedroam_calibration_support import text
from scripts.pedroam_calibration import pmsd_f122_source_width as f122
from scripts.pedroam_calibration.pmsd_f116_whole_walk import anchor_record,phi
from scripts.pedroam_calibration.pmsd_f120_center_width import metrics

LOCK="f01bc3209e050f429daadafb1aeb4dd82dcd0cbae8d1213d1e36614046483267"
SCORES="0d220e2bf756201a803ffeb4eb70984f35bc4c88c49b6f0e776c1c165d1cfc75"
SHIFTS=(-NS//4,0,NS//4)
MAX_PAIR=150_000_000
GUARD=1_000_000
GAP=1_250_000_000
SIDES={"left":(-1,),"right":(1,),"both":(-1,1)}
ARMS=("base","ref_left","ref_right","ref_both","phone_left","phone_right","phone_both")
def get_original_reference(path,expected):
    accepted={}
    with zipfile.ZipFile(path) as z:
        assert hashlib.file_digest(z.open(f122.GT),"sha256").hexdigest()==expected
        with text(z,f122.GT) as f:
            for q in csv.DictReader(f):
                if q["gt_valid"].lower() not in ("true","1","1.0"):continue
                assert q["match_method"]=="nearest"
                t=int(Decimal(q["observation_utc_seconds"])*NS)
                src=int(Decimal(q["nearest_gt_utc_seconds"])*NS)
                assert abs(t-src-int(Decimal(q["nearest_time_difference_s"])*NS))<=1
                assert t not in accepted
                accepted[t]=src
    assert len(set(accepted.values()))==len(accepted)
    return accepted
def safe_source(t,grid,w,exclude,forced_cell=None):
    cell=grid.index(t)
    ok=(t not in exclude and cell in w and cell!=grid.q
        and grid.index(t-GUARD)==grid.index(t+GUARD)==cell)
    return ok and (forced_cell is None or forced_cell==cell)
def pair_for_side(grid,w,sign,g,native,exclude):
    cells=[c for c in w if sign*(c-grid.q)>0]
    for cell in sorted(cells,key=lambda c:abs(c-grid.q)):
        start=grid.start_ns+cell*NS
        a,b=np.searchsorted(native,(start,start+NS))
        c,d=np.searchsorted(g,(start,start+NS))
        pairs=[]
        for i in range(a,b):
            t=int(native[i])
            if not safe_source(t,grid,w,exclude,cell):continue
            for j in range(c,d):
                dt=abs(int(g[j])-t)
                if dt<=MAX_PAIR:
                    # Fix pair choice without reading either spatial measurement.
                    pairs.append((dt,abs(t-(start+NS//2)),i,j))
        if pairs:
            _,_,i,j=min(pairs)
            return i,j,cell
    return None
def predict(s,endpoint,anchor_times,anchor_points,added_t=(),added_p=()):
    t=(np.array([*anchor_times,*added_t],dtype=np.int64)-s)/NS
    x=np.vstack([anchor_points,*added_p])
    L=float(np.linalg.norm(endpoint[1]-endpoint[0]));u=(endpoint[1]-endpoint[0])/L
    assert len(t)==len(x) and np.all(t>0) and np.all(t<24) and len(set(t))==len(t)
    K=phi(t[:,None],t[None,:]);w=np.linalg.solve(K+1.15*np.eye(len(t)),phi(t,12.))
    return float(L/2+w@((x-endpoint[0])@u-L*t/24))
def select_and_run(z,base,native):
    s,i,j,k,w,_=z;g,pe,q,r,rp,valid,_=base;gr=Grid(s,s+24*NS,NS);mid=s+12*NS
    brackets_each={d:brackets(r,mid+d,GAP) for d in SHIFTS}
    if brackets_each[0] is None:return None,"no_nominal_label"
    excluded={int(native[h]) for b in brackets_each.values() if b is not None for h in b}
    sel={d:pair_for_side(gr,w,d,g,native,excluded) for d in (-1,1)}
    if any(x is None for x in sel.values()):
        return None,("missing_both" if all(x is None for x in sel.values()) else "missing_left" if sel[-1] is None else "missing_right")
    assert sel[-1][0]!=sel[1][0] and sel[-1][1]!=sel[1][1]
    assert all(safe_source(int(native[x[0]]),gr,w,excluded,x[2]) and gr.index(int(g[x[1]]))==x[2] for x in sel.values())
    assert all(gr.index(int(g[h])) not in w for h in k)
    def preds(native_times):
        e=pe[[i,j]]; pp={"base":predict(s,e,g[k],pe[k])}
        for src in ("ref","phone"):
            for name,sides in SIDES.items():
                picks=[sel[d] for d in sides]
                ts=[int(native[t]) if native_times and src=="ref" else int(g[h]) for t,h,_ in picks]
                pos=[rp[t] if src=="ref" else pe[h] for t,h,_ in picks]
                assert all(gr.index(v) in w and gr.index(v)!=gr.q for v in ts)
                assert len(pos)==len(sides)
                pp[f"{src}_{name}"]=predict(s,e,g[k],pe[k],ts,pos)
        return pp
    A=preds(False);B=preds(True)
    labels={}
    for d,b in brackets_each.items():
        rr=anchor_record(z,g,pe,q,r,rp,valid,d)
        if rr is None:continue
        assert abs(A["base"]-rr[7])<1e-10
        labels[d]=float(rr[0]+rr[7])
    sep=[float(abs(int(native[t])-int(g[h]))/1e6) for t,h,_ in sel.values()]
    lag=[float(abs(int(g[h])-int(mid))/NS) for _,h,_ in sel.values()]
    return dict(matched=A,native_times=B,labels=labels,pair_separation_ms=sep,distance_from_midpoint_s=lag,
                cells=[sel[d][2]-gr.q for d in (-1,1)]),"retained"
def summarize(rows,d,kind,fixed_halfwidth):
    target=np.array([x["labels"][d] for x in rows])
    pp={a:np.array([x[kind][a] for x in rows]) for a in ARMS}
    err={a:np.abs(v-target) for a,v in pp.items()}
    out={a:metrics(v-target,np.full(len(rows),fixed_halfwidth)) for a,v in pp.items()}
    contrasts={}
    for a in ARMS[1:]:
        b=err["base"]-err[a]
        contrasts[a+"_vs_base"]={"MAE_gain":float(b.mean()),"improved":int((b>1e-9).sum()),"worse":int((b< -1e-9).sum())}
    for key in SIDES:
        b=err[f"phone_{key}"]-err[f"ref_{key}"]
        contrasts[f"ref_vs_phone_{key}"]={"MAE_gain":float(b.mean()),"improved":int((b>1e-9).sum()),"worse":int((b< -1e-9).sum())}
    return dict(n=len(rows),scores=out,contrasts=contrasts)
def run(a):
    assert f122.sha(a.lock)==LOCK and f122.sha(a.scores)==SCORES
    l=json.loads(a.lock.read_text());prior=json.loads(a.scores.read_text())
    ids,cnt,inp,g,q,base=f122.candidate(a.archive,True)
    assert cnt==l["counts"] and inp==l["input"] and f122.f120.mask_sha(ids)==l["input_mask_sha"]
    native_map=get_original_reference(a.archive,l["input"]["members"][f122.GT])
    native=np.asarray([native_map[int(t)] for t in base[3]],dtype=np.int64)
    assert np.all(np.diff(native)>0)
    rv=np.asarray([anchor_record(z,*base[:-1])[0] for z in ids])
    assert abs(np.abs(rv).mean()-prior["primary"]["scores"]["geometry"]["MAE"])<1e-12
    chosen=[]; fails=Counter()
    for z in ids:
        r,k=select_and_run(z,base,native);fails[k]+=1
        if r is not None:chosen.append(r)
    assert chosen
    common=[r for r in chosen if all(d in r["labels"] for d in SHIFTS)]
    h=l["constants_halfwidth_m"]["source_90_abs_residual"]
    q=lambda x:np.quantile(x,[.05,.5,.95,1.]).tolist()
    return dict(scope="post-score S8 position-only positive control, fixed bridge, no fit, same walk",
        n_locked=len(ids),eligibility=dict(fails),fixed_full_width_m=2*h,
        pair_separation_ms_q05_p50_p95_max=q(np.array([z["pair_separation_ms"] for z in chosen]).ravel()),
        distance_from_midpoint_s_q05_p50_p95_max=q(np.array([z["distance_from_midpoint_s"] for z in chosen]).ravel()),
        left_cells=dict(Counter(str(z["cells"][0]) for z in chosen)),right_cells=dict(Counter(str(z["cells"][1]) for z in chosen)),
        primary=summarize(chosen,0,"matched",h),exact_timestamp_nominal=summarize(chosen,0,"native_times",h),
        sensitivity_common={str(d/NS):summarize(common,d,"matched",h) for d in SHIFTS})
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path);p.add_argument("lock",type=Path)
    p.add_argument("scores",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(run(a),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()
