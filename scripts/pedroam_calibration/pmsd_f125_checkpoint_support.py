"""Audit timestamped independent checkpoints without reading position labels or scoring."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

SEQ=("construction_seq1","construction_seq2","stadtgarten_seq1","stadtgarten_seq2")
def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def summary(x):
    return [float(v) for v in np.quantile(x,[0.,.5,.95,1.])] if len(x) else []
def audit(root):
    out={}
    for n in SEQ:
        f=root/"ground_truth"/(n+".csv")
        with f.open(newline="") as s:
            rows=[(z["point_id"],float(z["timestamp"]),z["env"]) for z in csv.DictReader(s)]
        rows.sort(key=lambda x:x[1])
        assert len(rows)==len(set(z[0] for z in rows))
        t=np.array([z[1] for z in rows]);g=np.diff(t);assert np.all(g>0)
        p=root/"data"/n/"rtk.txt"
        # Use only native times and status; no coordinate values enter this audit.
        x=np.loadtxt(p,usecols=(0,4));ts=x[:,0];assert np.all(np.diff(ts)>=0)
        report={}
        for half in (5,12,30,60):
            L=np.r_[np.inf,g]<=half;R=np.r_[g,np.inf]<=half
            report[str(half)]={"before":int(L.sum()),"after":int(R.sum()),"both_sides":int((L&R).sum())}
        nr=np.searchsorted(ts,t).clip(1,len(ts)-1)
        dist=np.minimum(abs(t-ts[nr-1]),abs(t-ts[nr]))
        out[n]=dict(checkpoints=len(t),span_s=float(t[-1]-t[0]),min_median_q95_max_intercheckpoint_s=summary(g),
            flank_distinct_checkpoints=report,native_rtk_rows=len(ts),rtk_reported_status_counts={str(int(j)):int((x[:,1]==j).sum()) for j in np.unique(x[:,1])},
            nearest_rtk_time_difference_s_min_med_p95_max=summary(dist),checkpoint_csv_sha256=digest(f),rtk_txt_sha256=digest(p))
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("rtk_repo",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(dict(repo="Willyzw/rtk-slam-eval",pinned_rev="f2921a58caf5a87c1f4f73b48c6f2a5e35f92924",
        scope="time support only, no coordinate labels parsed",sequences=audit(a.rtk_repo)),sort_keys=True,separators=(",",":"))+"\n")
if __name__=="__main__":main()
