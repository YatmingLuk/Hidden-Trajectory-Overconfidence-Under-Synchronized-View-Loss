"""F123: diagnostic signed center decomposition on F122's already scored walk."""
import argparse,json
from pathlib import Path
import numpy as np
from pmsd.tampere import NS, brackets
from scripts.pedroam_calibration import pmsd_f122_source_width as old
from scripts.pedroam_calibration.pmsd_f116_whole_walk import anchor_record, phi

LOCK="f01bc3209e050f429daadafb1aeb4dd82dcd0cbae8d1213d1e36614046483267"
SCORES="0d220e2bf756201a803ffeb4eb70984f35bc4c88c49b6f0e776c1c165d1cfc75"
OFFSETS=(-NS//4,0,NS//4)
MAX_GAP=1_250_000_000
def within(rt,rp,v,t):
    b=brackets(rt,int(t),MAX_GAP)
    if b is None or not all(v[z] for z in b):return None
    i,j=b
    if i==j:return rp[i]
    return rp[i]+(rp[j]-rp[i])*((int(t)-int(rt[i]))/(int(rt[j])-int(rt[i])))
def summary(a):
    q=np.quantile(a,[.05,.50,.95])
    return dict(n=len(a),mean_signed_m=float(np.mean(a)),MAE_m=float(np.mean(np.abs(a))),
        signed_q05_q50_q95_m=q.tolist(),median_abs_m=float(np.median(np.abs(a))),
        neg=int((a<0).sum()),pos=int((a>0).sum()))
def one(z,base,offset):
    s,i,j,k,_,_=z;g,p,q,rt,rp,valid=base
    ix=[i,j,*k]; p_in=p[ix]; t=(g[k]-s)/NS; mid=s+12*NS
    weights=np.linalg.solve(phi(t[:,None],t[None,:])+1.15*np.eye(2),phi(t,12.))
    endpoint=np.array([.5-weights@(1-t/24),.5-weights@(t/24)])
    coef=np.r_[endpoint,weights]; assert abs(coef.sum()-1)<1e-12
    pc=coef@p_in; u=(p[j]-p[i])/np.linalg.norm(p[j]-p[i])
    target=within(rt,rp,valid,mid+offset)
    nominal=anchor_record(z,*base,offset)
    if target is None or nominal is None:return None
    raw=float((target-pc)@u)
    assert abs(raw-nominal[0])<2e-9
    refs=[within(rt,rp,valid,int(g[z0])+offset) for z0 in ix]
    if any(z0 is None for z0 in refs):return None
    arr=np.asarray(refs);delta=(arr-p_in)@u
    E=float(coef[:2]@delta[:2]);A=float(coef[2:]@delta[2:])
    S=float((target-coef@arr)@u)
    # Literal 2x2 interventions, at fixed observed chord and unchanged anchor weights.
    ep=arr.copy();ep[2:]=p_in[2:]
    an=arr.copy();an[:2]=p_in[:2]
    endpoint_only=float((target-coef@ep)@u);anchor_only=float((target-coef@an)@u)
    assert np.max(np.abs([raw-E-A-S,endpoint_only-(A+S),anchor_only-(E+S)]))<1e-8
    assert abs(float(((target-(coef@(p_in+np.array([2.3,-3.4]))))@u))-raw+np.array([2.3,-3.4])@u)<1e-8
    vdir=arr[1]-arr[0]
    if np.linalg.norm(vdir)>=2:
        axisdiff=float((target-pc)@(vdir/np.linalg.norm(vdir)-u))
    else:axisdiff=None
    # Geometry holds times of the selected phone fixes; this optional contrast
    # isolates a move from their actual-time reference points to nominal endpoints.
    r1=within(rt,rp,valid,s+offset);r2=within(rt,rp,valid,s+24*NS+offset)
    timing=None if r1 is None or r2 is None else float((coef[:2]@(np.asarray([r1,r2])-arr[:2]))@u)
    return dict(observed_error=raw,endpoint_component=E,anchor_component=A,reference_path_residual=S,
        replace_endpoints_only_error=endpoint_only,replace_anchors_only_error=anchor_only,replace_both_error=S,
        absolute_endpoint=sum(abs(x) for x in delta[:2])/2,
        absolute_anchor=sum(abs(x) for x in delta[2:])/2,axis_change=axisdiff,endpoint_fix_vs_nominal=timing,
        endpoint_weight=float(coef[:2].sum()),anchor_weight=float(coef[2:].sum()))
def aggregate(rows):
    keys=list(rows[0])
    totals={k:summary(np.asarray([v[k] for v in rows if v[k] is not None])) for k in keys if any(v[k] is not None for v in rows)}
    ee=np.asarray([v["endpoint_component"] for v in rows]);aa=np.asarray([v["anchor_component"] for v in rows])
    r=np.array([v["observed_error"] for v in rows]);e1=np.array([v["replace_endpoints_only_error"] for v in rows])
    a1=np.array([v["replace_anchors_only_error"] for v in rows]);s=np.array([v["replace_both_error"] for v in rows])
    def count(t):return int(np.sum(t))
    m=lambda z:float(np.mean(np.abs(z)))
    e_sh=.5*(m(r)-m(e1)+m(a1)-m(s));a_sh=.5*(m(r)-m(a1)+m(e1)-m(s))
    assert abs((e_sh+a_sh)-(m(r)-m(s)))<1e-10
    ai=[v for v in rows if v["axis_change"] is not None]
    u0=np.array([v["observed_error"] for v in ai]);u1=u0+np.array([v["axis_change"] for v in ai])
    return dict(n=len(rows),summaries=totals,axis_only=dict(observed=summary(u0),reference_axis=summary(u1),
        improves=int(np.sum(abs(u1)<abs(u0)))),

        signs=dict(same_endpoint_and_anchor=count(ee*aa>0),opposite_endpoint_and_anchor=count(ee*aa<0),
           endpoint_abs_component_larger=count(abs(ee)>abs(aa)),anchor_abs_component_larger=count(abs(aa)>abs(ee)),
           endpoints_only_improve_abs=count(abs(e1)<abs(r)),anchors_only_improve_abs=count(abs(a1)<abs(r)),
           both_improve_abs=count(abs(s)<abs(r))),
        symmetrized_MAE_reduction_m=dict(endpoint=e_sh,anchor=a_sh,joint=m(r)-m(s)))
def run(a):
    assert old.sha(a.lock)==LOCK and old.sha(a.scores)==SCORES
    l=json.loads(a.lock.read_text());prev=json.loads(a.scores.read_text())
    assert old.sha(a.archive)==l["archive_sha"]
    ids,cnt,inp,g,q,raw=old.candidate(a.archive,True)
    assert cnt==l["counts"] and inp==l["input"] and old.f120.mask_sha(ids)==l["input_mask_sha"]
    base=raw[:-1]
    allerr=[anchor_record(z,*base) for z in ids]
    assert all(v is not None for v in allerr)
    mae=float(np.mean([abs(x[0]) for x in allerr]))
    assert abs(mae-prev["primary"]["scores"]["geometry"]["MAE"])<1e-10
    branches={d:[one(z,base,d) for z in ids] for d in OFFSETS}
    common=[i for i in range(len(ids)) if all(z[i] is not None for z in branches.values())]
    nom=aggregate([r for r in branches[0] if r is not None])
    return dict(scope="post-score diagnostic on F122 only; no fit, no new forecast or test use",
        session=l["session"],locked_windows=len(ids),reproduced_original_MAE_m=mae,reference=raw[-1],
        nominal=nom,n_common=len(common),common_sensitivity={str(d/NS):aggregate([rows[i] for i in common]) for d,rows in branches.items()})
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path);p.add_argument("lock",type=Path)
    p.add_argument("scores",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(run(a),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()
