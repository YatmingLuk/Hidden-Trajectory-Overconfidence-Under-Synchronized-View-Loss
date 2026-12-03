"""Tampere S2 Samsung ingest audit; no model fit and no raw coordinates exported."""
import argparse,csv,json,math
from collections import Counter
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from pmsd.design import Grid,block,offsets

NS=10**9
# Configuration is for pinned 2023-08 data only.
GPST_MINUS_UTC=18

def phone(path):
    gps=[]; imu=[]
    with path.open(newline='',encoding='utf-8-sig') as f:
        for r in csv.reader(f):
            if not r:continue
            if r[0]=='Fix' and len(r)==14 and r[1]=='gps':
                lat,lon,alt=map(float,r[2:5]); utc=int(r[8])*10**6; mono=int(r[11])
                if math.isfinite(lat+lon+alt) and abs(lat)<90 and abs(lon)<180:
                    gps.append((utc,mono,lat,lon))
            if r[0]=='ACC' and len(r)==7:
                utc=int(r[1])*10**6;mono=int(r[2])
                if all(math.isfinite(float(v)) for v in r[3:6]):imu.append((utc,mono))
    if len(gps)<100 or len(imu)<100:raise ValueError('insufficient read')
    times=np.array([x[0] for x in gps],dtype=np.int64)
    if np.any(np.diff(times)<=0):raise ValueError('phone GPS UTC not strictly increasing')
    offsets=sorted(x[0]-x[1] for x in gps)
    anchor=int(offsets[len(offsets)//2])
    im=np.array([x[1]+anchor for x in imu],dtype=np.int64)
    async_err=np.array([x[0]-(x[1]+anchor) for x in imu],dtype=np.int64)
    return times,np.array([x[2:] for x in gps]),np.sort(im),np.array(offsets,dtype=np.int64)-anchor,async_err,np.sort(np.array([x[0] for x in imu],dtype=np.int64))

def reference(path):
    with path.open(encoding='utf-8-sig') as f:
        rows=[]; declared=False
        for line in f:
            if line.startswith('%'):
                if line.lstrip('% ').startswith('GPST '):declared=True
                continue
            if not line.strip():continue
            h=line.split()
            dt=datetime.strptime(h[0]+' '+h[1],'%Y/%m/%d %H:%M:%S.%f').replace(tzinfo=timezone.utc)
            # Pinned 2023 GPST -> UTC, then work in absolute integer nanoseconds.
            rows.append(((int(dt.timestamp())-GPST_MINUS_UTC)*NS+dt.microsecond*1000,
                        float(h[2]),float(h[3]),int(h[5]),float(h[7]),float(h[8])))
    if not declared or len(rows)<100:raise ValueError('unverified RTKLIB GPST format')
    t=np.array([x[0] for x in rows],dtype=np.int64)
    if np.any(np.diff(t)<=0):raise ValueError('reference clock not strictly increasing')
    return t,np.array([x[1:3] for x in rows]),np.array([x[3:] for x in rows])

def xy(ll,origin):
    # Local tangent-plane approximation only for short-distance ingest diagnostics.
    rad=np.pi/180; north=(ll[:,0]-origin[0])*rad
    east=(ll[:,1]-origin[1])*rad*np.cos(origin[0]*rad)
    return 6371008.8*np.column_stack((east,north))

def brackets(t,q,max_gap):
    i=np.searchsorted(t,q)
    if i<len(t) and t[i]==q:return (i,i)
    if i==0 or i==len(t) or t[i]-t[i-1]>max_gap:return None
    return (i-1,i)

def support(g,imu,r,rp,bounds):
    ctr=Counter()
    supported=set()
    for st in range((int(bounds[0])//NS+31)*NS,int(bounds[1])-24*NS+1,24*NS):
        end=st+24*NS; mid=st+12*NS;ctr['attempted']+=1
        an=brackets(r,st,int(NS*1.25));bn=brackets(r,end,int(NS*1.25));qn=brackets(r,mid,int(NS*1.25))
        if not all(x is not None for x in (an,bn,qn)):
            ctr['reference_unavailable']+=1;continue
        if np.linalg.norm(rp[bn[0]]-rp[an[0]])<2:
            ctr['short_chord']+=1;continue
        grid=Grid(st,end,NS);w=block(grid,10)
        def map_obs(stream):
            edges=st+np.array(grid.domain,dtype=np.int64)*NS
            n=np.searchsorted(stream,edges+NS)-np.searchsorted(stream,edges)
            return {j:[()]*int(k) for j,k in zip(grid.domain,n)}
        A=map_obs(g);B=map_obs(imu)
        if not A[grid.q] or not B[grid.q]:
            ctr['naturally_missing_target']+=1;continue
        cand_k=offsets(grid,w,B)
        if not cand_k:
            ctr['no_exact_positive_exchange']+=1;continue
        ctr['valid_shift']+=1;ctr['both_signs']+=any(k<0 for k in cand_k) and any(k>0 for k in cand_k)
        supported.add(st)
    return dict(ctr),supported

def run(log,refs):
    g,gpos,imu,anchor_res,imu_sys,logged=phone(log); cand=[]
    for fn in refs:
        t,p,qual=reference(fn)
        lo=max(t[0],g[0]);hi=min(t[-1],g[-1])
        cand.append(dict(name=fn.name,matches=int(((g>=t[0])&(g<=t[-1])).sum()),overlap_s=max(0.,(int(hi)-int(lo))/NS)))
    order=sorted(range(len(cand)),key=lambda i:cand[i]['matches'],reverse=True)
    if cand[order[0]]['matches']<100 or (len(order)>1 and cand[order[0]]['matches']-cand[order[1]]['matches']<100):
        raise ValueError('reference matching ambiguous by declared timebase')
    r,rpos,qual=reference(refs[order[0]])
    origin=rpos[0]; rp=xy(rpos,origin);gp=xy(gpos,origin)
    diffs=[]
    for t,p in zip(g,gp):
        b=brackets(r,t,int(NS*1.25))
        if b is None:continue
        i,j=b
        q=rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((t-r[i])/(r[j]-r[i]))
        diffs.append(float(np.linalg.norm(p-q)))
    bounds=(max(g[0],imu[0],r[0]),min(g[-1],imu[-1],r[-1]))
    primary,ws=support(g,imu,r,rp,bounds)
    variants={}
    for name,stream in [('event_clock_minus_50ms',imu-50_000_000),('event_clock_plus_50ms',imu+50_000_000),('logged_utc_column',logged)]:
        rr,wr=support(g,stream,r,rp,bounds)
        variants[name]=dict(counts=rr,gained_vs_event=len(wr-ws),lost_vs_event=len(ws-wr))
    median=lambda v: float(np.median(v))
    return dict(scope='one generic walking traversal; phone vs independently carried reference, no model or metro claim',
       search='time-only GPST minus 18s; mount offset not removed; raw reference positions never fitted to phone',
       phone_valid_gps=len(g),phone_valid_accelerometer=len(imu),reference_candidates=cand,
       accepted_reference=cand[order[0]]['name'],reference_quality_codes=dict(Counter(map(int,qual[:,0]))),
       reference_median_reported_sd_m=[median(qual[:,1]),median(qual[:,2])],
       anchor_max_abs_residual_ms=float(np.max(np.abs(anchor_res))/10**6),
       accel_logged_utc_vs_event_clock_abs_median_ms=median(np.abs(imu_sys))/10**6,
       accel_median_interval_ms=median(np.diff(imu))/10**6,
       matched_gps_rows=len(diffs),gps_to_interpolated_reference_distance_m={'median':median(diffs),'p95':float(np.percentile(diffs,95))} if diffs else None,
       window_protocol='24s nonoverlap, 1s grid, 10-cell block; 30s startup screen; 1.25s reference bracket cap; reference-derived endpoints used for feasibility only',
       window_counts=primary,pair_support_clock_sensitivity=variants)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();l=sorted(a.source.rglob('log_*.txt'));r=sorted(a.source.rglob('*.pos'))
    if len(l)!=1 or len(r)!=2:raise ValueError('input scope mismatch')
    a.out.write_text(json.dumps(run(l[0],r),indent=2)+'\n')
