"""ULISS v2 feasibility audit: original valid streams and midpoint support, no fitting.
Never export raw positions, timestamps, participant measurements, or identities.
"""
import argparse, json, hashlib, re, struct, random
from collections import Counter
from pathlib import Path
import numpy as np
from pmsd.design import Grid, block, offsets, budget, sparse, SparseTooLarge

SEC=10**9

def ubx_messages(b):
    i=0
    while i+8<=len(b):
        s=b.find(b'\xb5\x62',i)
        if s<0 or s+8>len(b): return
        c,m,n=struct.unpack_from('<BBH',b,s+2)
        e=s+6+n
        if e+2>len(b):
            i=s+2
            continue
        a=z=0
        for x in b[s+2:e]:
            a=(a+x)&255; z=(z+a)&255
        if b[e:e+2]!=bytes((a,z)):
            i=s+2
            continue
        yield c,m,b[s+6:e]
        i=e+2

def position_records(path):
    """NAV-PVT valid fixes only. Audit raw message types and duplicate valid time tags."""
    msgs=Counter(); points={}; duplicates=0
    for c,m,p in ubx_messages(path.read_bytes()):
        msgs[f'{c:02x}/{m:02x}']+=1
        if (c,m)!=(1,7) or len(p)!=92: continue
        tow=struct.unpack_from('<I',p)[0]*10**6
        if p[20] not in (2,3,4) or not p[21]&1: continue
        lon,lat,hgt,msl,hacc=struct.unpack_from('<iiiiI',p,24)
        if abs(lat)>90*10**7 or abs(lon)>180*10**7: continue
        if tow in points:
            duplicates+=1
            continue
        points[tow]=(lat/10**7,lon/10**7,hacc/1000)
    return points,msgs,duplicates

def read_numeric(path,ncols):
    lines=path.read_text(encoding='utf-8-sig').splitlines()
    data=[]
    stored_index = ncols==3 and lines[0].strip().lower()==',tow,pos_x,pos_y'
    for i,line in enumerate(lines):
        if not line.strip(): continue
        cells=re.split(r'[,;\s]+',line.strip())
        if stored_index and i>0:
            if len(cells)!=ncols+1 or not cells[0].isdigit() or int(cells[0])!=len(data):
                raise ValueError('invalid reference index column')
            cells=cells[1:]
        if len(cells)!=ncols:
            if i==0: continue
            raise ValueError(f'invalid columns in {path.name}, line {i+1}')
        try: vals=[float(v) for v in cells]
        except ValueError:
            if i==0: continue
            raise
        if not np.isfinite(vals).all(): raise ValueError('non-finite CSV')
        data.append(vals)
    if not data: raise ValueError('empty CSV')
    return np.asarray(data)

def imu_records(a):
    t=np.rint(a[:,0]*SEC+a[:,1]).astype(np.int64)
    return np.sort(t)

def ref_value(t,xy,q,max_ns):
    i=np.searchsorted(t,q)
    if i<len(t) and t[i]==q: return xy[i],0
    if i==0 or i==len(t) or t[i]-t[i-1]>max_ns:return None,None
    return xy[i-1]+(xy[i]-xy[i-1])*((q-t[i-1])/(t[i]-t[i-1])),int(t[i]-t[i-1])

def audit_track(ref,gnss,imu,variant):
    # Same grid and block definitions as original protocol. Public tracks are generic
    # walking windows; boundary positions in this ingest test come from reference and
    # are NOT an independently acquired end-user endpoint stream.
    sec,stride,delta_ms,L=variant
    root=ref.parents[1]
    rr=read_numeric(ref,3)
    tt=np.rint(rr[:,0]*SEC).astype(np.int64)
    if np.any(np.diff(tt)<=0): raise ValueError('nonmonotonic or duplicate reference')
    aa=read_numeric(imu,5); bb=imu_records(aa)
    pos,types,dup=position_records(gnss)
    gt_gaps=np.diff(tt)/SEC; at=np.array(sorted(pos),dtype=np.int64)
    stats=dict(name=root.name,gnss_total_valid=len(at),imu_records=len(bb),reference_rows=len(tt),
               gnss_message_counts=types,duplicate_valid_gnss_time=dup,
               reference_median_interval_ms=float(np.median(gt_gaps)*1000),
               imu_median_interval_ms=float(np.median(np.diff(bb))/10**6),
               gnss_median_interval_ms=float(np.median(np.diff(at))/10**6) if len(at)>1 else None)
    if not len(at):
        stats['status']='no_valid_nav_pvt';return stats
    lo=max(tt[0],at[0],bb[0]);hi=min(tt[-1],at[-1],bb[-1])
    stats['joint_span_s']=max(0.,float((hi-lo)/SEC))
    ctr=Counter(); obs=Counter(); max_sparse=0
    for a in range((int(lo)//SEC+40+1)*SEC,int(hi)-sec*SEC+1,stride*SEC):
        b=a+sec*SEC;q=a+sec*SEC//2
        ctr['attempted']+=1
        av,ga=ref_value(tt,rr[:,1:3],a,SEC//2)
        bv,gb=ref_value(tt,rr[:,1:3],b,SEC//2)
        yv,gy=ref_value(tt,rr[:,1:3],q,SEC//2)
        if av is None or bv is None or yv is None:
            ctr['reference_missing_or_bracket_gt_0.5s']+=1;continue
        if np.linalg.norm(av-bv)<2.:
            ctr['endpoint_chord_below_2m']+=1;continue
        g=Grid(a,b,delta_ms*10**6);w=block(g,L)
        if not w: ctr['no_block']+=1;continue
        def map_times(v):
            jj=np.searchsorted(v,a+np.array(g.domain,dtype=np.int64)*g.step_ns)
            jj2=np.searchsorted(v,a+(np.array(g.domain,dtype=np.int64)+1)*g.step_ns)
            return {x:[()] * int(n) for x,n in zip(g.domain,jj2-jj)}
        a1,b1=map_times(at),map_times(bb)
        if not a1[g.q] or not b1[g.q]:
            ctr['target_naturally_missing']+=1;continue
        ctr['quality_candidate']+=1
        # Enforce nonzero natural support in A both inside and outside the imposed block
        if not any(a1[i] for i in w) or not any(a1[i] for i in g.domain if i not in w):
            ctr['position_support_insufficient']+=1;continue
        off=offsets(g,w,b1)
        if not off:
            ctr['no_exact_positive_exchange']+=1;continue
        ctr['supported_any_sign']+=1
        ctr['supported_negative']+=any(k<0 for k in off)
        ctr['supported_positive']+=any(k>0 for k in off)
        ctr['supported_both']+=any(k<0 for k in off) and any(k>0 for k in off)
        for k in off:obs[k]+=1
        try:
            n,sm=sparse(g,w,a1,b1,random.Random(100+ctr['attempted']),cap=50_000)
        except SparseTooLarge:
            ctr['sparse_state_cap']+=1
        else:
            if sm:
                ma,mb=sm
                assert budget(a1,ma)==budget(a1,w) and budget(b1,mb)==budget(b1,w) and set(ma)&set(mb)=={g.q}
                ctr['sparse_exact_draws']+=1
                max_sparse=max(max_sparse,n)
            else:
                ctr['sparse_empty']+=1
    stats.update(status='window_ingest_only',window_counts=ctr,eligible_shift_counts=obs,max_sparse_support=max_sparse)
    return stats

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--archive',type=Path,required=True)
    a=p.parse_args()
    refs=sorted(a.root.rglob('gt_trajectory.csv'))
    if len(refs)!=6: raise ValueError('expected six reference trajectories')
    variants=[(24,24,1000,10),(48,48,1000,14),(24,24,2000,6)]
    runs=[]
    for v in variants:
        summary=[]
        for f in refs:
            root=f.parents[1]; gs=list(root.rglob('gnss.ubx')); acc=list(root.rglob('acceleration.csv'))
            if len(gs)!=1 or len(acc)!=1: raise ValueError(f'ambiguous files under {root.name}')
            summary.append(audit_track(f,gs[0],acc[0],v))
        runs.append(dict(window_s=v[0],stride_s=v[1],step_ms=v[2],block_cells=v[3],tracks=summary))
    report=dict(status='descriptive_ingest_only_no_models_no_metro',doi='10.57745/ZCBIIB',data_version='2.0',
     archive_sha256=hashlib.sha256(a.archive.read_bytes()).hexdigest(),participants=2,tracks=6,
     metadata_limit='At most two participant-disjoint groups; no honest three-way split. No phone/foot body frame alignment, outdoor transfer boundary, natural logger state, or midpoint reference absolute accuracy established.',
     variants=runs)
    a.out.write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__': main()
