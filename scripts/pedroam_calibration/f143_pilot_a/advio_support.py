"""Outcome-blind check of natural handset support and manual visual fix times."""
from pathlib import Path
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from hashlib import file_digest
import csv,json,sys,math
import numpy as np
from pmsd.design import Grid,block,offsets
from pmsd.tampere import NS,xy,brackets
from scripts.vienna_score import nearest,GAP
FIT="582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a"

def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f):
            if row:
                try:t=round(Decimal(row[0].strip())*NS)
                except (InvalidOperation,ValueError):continue
                yield t,row
def n(t,s,a,b):
    return int(np.searchsorted(t,s+b*NS)-np.searchsorted(t,s+a*NS))

def screen(d,cut):
    gps=defaultdict(set);nc=Counter()
    for t,row in read(d/'platform-locations.csv'):
        nc['position_rows']+=1
        lat,lon,qual=map(float,row[1:4])
        if not (-90<lat<90 and -180<lon<180 and math.isfinite(qual) and qual>=0) or (lat,lon)==(0,0):
            nc['platform_locations_invalid']+=1;continue
        gps[t].add((lat,lon))
    g=np.array(sorted(k for k,v in gps.items() if len(v)==1),dtype=np.int64)
    acc=np.array(sorted(t for t,row in read(d/'accelerometer.csv') if len(row)>=4 and all(math.isfinite(float(v)) for v in row[1:4])),dtype=np.int64)
    # First CSV column only; independent fixpoint coordinates are not parsed.
    ref=np.array(sorted({t for t,_ in read(d/'fixpoints.csv')}),dtype=np.int64)
    out=dict(n_platform_position_epochs=len(g),n_acceleration_rows=len(acc),
         n_manual_visual_fix_times=len(ref),native_counts=dict(nc),manual_fix_positions_read=False)
    if len(g)==0 or len(acc)==0:return out
    ll=np.array([next(iter(gps[t])) for t in g]);pos=xy(ll,ll[0])
    lo=max(g[0],acc[0]);hi=min(g[-1],acc[-1]);ct=Counter();solo=[0,0];matched=[0,0]
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        ct['input_windows']+=1;e=s+24*NS
        timed=len(ref)>0 and brackets(ref,s+12*NS,GAP) is not None
        ct['manual_fix_time_support_before_input_checks']+=int(timed)
        i,j=nearest(g,s),nearest(g,e)
        if i is None or j is None:ct['missing_native_endpoints']+=1;continue
        ct['both_native_endpoints']+=1
        chord=float(np.linalg.norm(pos[j]-pos[i]))
        if chord<2:ct['short_chord']+=1;continue
        gr=Grid(s,e,NS)
        if not n(g,s,gr.q,gr.q+1) or not n(acc,s,gr.q,gr.q+1):
            ct['input_query_cell_missing']+=1;continue
        off=offsets(gr,block(gr,10),{k:[None]*n(acc,s,k,k+1) for k in gr.domain})
        if not any(k>0 and -k in off for k in off):
            ct['no_exact_mirrored_mask']+=1;continue
        c=int(chord/24>=cut)
        solo[c]+=1;matched[c]+=int(timed)
    return dict(out,counts=dict(ct),input_overlap_s=(hi-lo)/NS,
         max_platform_gap_s=max(np.diff(g),default=0)/NS,
         min_manual_fix_gap_s=min(np.diff(ref),default=0)/NS,
         input_only_context=[int(x) for x in solo],also_have_manual_time_context=[int(x) for x in matched],
         dense_pose_read=False,scores_computed=False)
if __name__=='__main__':
    _,root,fit,out=sys.argv
    with open(fit,'rb') as f:assert file_digest(f,'sha256').hexdigest()==FIT
    cut=json.loads(Path(fit).read_text())['fit']['context_cut']
    x={k:screen(Path(root)/k,cut) for k in [f'advio-{i}' for i in range(20,24)]}
    Path(out).write_text(json.dumps(x,sort_keys=True,indent=2)+'\n')
    for k,v in x.items():print(k,v)
