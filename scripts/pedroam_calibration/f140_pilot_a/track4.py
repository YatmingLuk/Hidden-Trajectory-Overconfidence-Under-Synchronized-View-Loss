"""F140: count native paired support without accessing reference coordinates."""
from pathlib import Path
from zipfile import ZipFile
from collections import Counter, defaultdict
from decimal import Decimal
import hashlib, io, json, sys
import numpy as np
from pmsd.design import Grid, block, offsets
from pmsd.tampere import xy, NS, brackets
from scripts.vienna_score import nearest, GAP

FIT="582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a"
RAW="0c96752664e0074b809d0c5f05aeab4f950b3070f3580ff22b081081defd0178"
REF="f3ba0139a2d3bb8e746ae81d23bb6f30614851df2819a81bde4994cf50b816d3"
def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def tick(t):
    return round(Decimal(t.decode())*NS)
def parse(p):
    x=defaultdict(set);acc=[];pts=[];counts=Counter();clock=Counter()
    with open(p,'rb') as f:
        for row in f:
            fields=row.rstrip().split(b',')
            k=fields[0]
            if k==b'POSI':
                pts.append(tick(fields[1]))
                continue
            if k==b'ACCE':
                if len(fields)==5 and all(np.isfinite(float(v)) for v in fields[2:]):
                    acc.append(tick(fields[1]))
                continue
            if k!=b'GPVT':continue
            counts['GPVT']+=1
            d,cs=b','.join(fields[2:]).split(b'*')
            ch=0
            for v in d[1:]:ch^=v
            if ch!=int(cs,16):
                counts['bad_checksum']+=1;continue
            msg=d.split(b',')
            if len(msg)<7 or not msg[6] or int(msg[6])<=0 or not msg[1] or not msg[2] or not msg[4]:
                counts['no_fix']+=1;continue
            if msg[3] not in (b'N',b'S') or msg[5] not in (b'E',b'W'):
                counts['no_direction']+=1;continue
            t=tick(fields[1]); ur=msg[1]
            utc=(int(ur[:2])*3600+int(ur[2:4])*60)*NS+tick(ur[4:])
            clock[int(((t-utc)% (86400*NS))/10**6)]+=1
            a,b=float(msg[2]),float(msg[4])
            y=a//100+(a%100)/60; z=b//100+(b%100)/60
            y*=1 if msg[3]==b'N' else -1
            z*=1 if msg[5]==b'E' else -1
            if not (abs(y)<=90 and abs(z)<=180):
                counts['out_of_bounds']+=1;continue
            counts[f'quality_{int(msg[6])}']+=1
            x[t].add((y,z))
    t=np.array(sorted(k for k in x if len(x[k])==1),dtype=np.int64)
    pos=np.array([next(iter(x[j])) for j in t])
    return t,xy(pos,pos[0]),np.asarray(sorted(acc),dtype=np.int64),pts,counts,clock
def test(g,pos,acc,rt,start,end,cut):
    cnt=Counter();cases=[]
    for s in range((int(start)//NS+31)*NS,int(end)-24*NS+1,24*NS):
        e=s+24*NS; mid=s+12*NS
        cnt['candidate']+=1
        if not brackets(rt,mid,GAP):
            cnt['no_reference_time_bracket']+=1;continue
        i,j=nearest(g,s),nearest(g,e)
        if i is None or j is None:
            cnt['no_input_endpoint_550ms']+=1;continue
        chord=float(np.linalg.norm(pos[j]-pos[i]))
        if chord<2:
            cnt['short_chord']+=1;continue
        gr=Grid(s,e,NS)
        def n(t,k):
            return int(np.searchsorted(t,s+(k+1)*NS)-np.searchsorted(t,s+k*NS))
        if not n(g,gr.q) or not n(acc,gr.q):
            cnt['native_query_cell_missing']+=1;continue
        off=offsets(gr,block(gr,10),{k:[None]*n(acc,k) for k in gr.domain})
        signs=[k for k in off if k>0 and -k in off]
        if not signs:
            cnt['no_exact_mirrored_pair']+=1;continue
        cases.append({'relative_start_s':(s-start)/NS,'context':int(chord/24>=cut),'observed_chord_mps':chord/24,'offset_cells':min(signs)})
        cnt['eligible_input_and_reference_time']+=1
    return cnt,cases
def main(raw,ref,fit,dest):
    assert (sha(raw),sha(ref),sha(fit))==(RAW,REF,FIT)
    cut=json.loads(Path(fit).read_text())['fit']['context_cut']
    with ZipFile(ref) as z:
        rt=np.load(io.BytesIO(z.read('GroundTruth_Python/GT_time.npy')),allow_pickle=False).reshape(-1)
        members=z.namelist()
    times=np.rint(rt*NS).astype(np.int64)
    assert np.all(np.diff(times)>0)
    g,pos,acc,pts,counts,clk=parse(raw)
    assert len(pts)==34 and min(pts)==137766*NS and max(pts)==round(138507.533*NS)
    lo=max(g[0],acc[0],times[0],min(pts));hi=min(g[-1],acc[-1],times[-1],max(pts))
    per,cases=test(g,pos,acc,times,lo,hi,cut)
    # Documented GPS-UTC 18 s conversion is a separate sensitivity branch,
    # not an alignment choice from model outputs or reference coordinates.
    g18=g+18*NS
    lo18=max(g18[0],acc[0],times[0],min(pts));hi18=min(g18[-1],acc[-1],times[-1],max(pts))
    per18,cases18=test(g18,pos,acc,times,lo18,hi18,cut)
    groups18=[sum(x['context']==i for x in cases18) for i in (0,1)]
    groups=[sum(x['context']==i for x in cases) for i in (0,1)]
    output=dict(fit_sha256=FIT,raw_sha256=RAW,reference_zip_sha256=REF,reference_members=members,
                reference_time_rows=len(times),reference_time_bounds_s=[times[0]/NS,times[-1]/NS],
                median_DT_reference_s=float(np.median(np.diff(times)))/NS,reference_coordinates_opened=False,
                reference_quality_provenance_verified=False,native_fix_unique=len(g),inertial_rows=len(acc),
                native_tags=counts,gps_minus_nmea_utc_ms_mod_day=clk,waypoint_time_rows=len(pts),window_rejections=per,
                lower_and_higher_context_counts=groups,frozen_floor_met=min(groups)>=5,supported_windows=cases,
                GPS_UTC_conversion_sensitivity=dict(GPVT_only_plus_s=18,window_rejections=per18,
                    lower_and_higher_context_counts=groups18,supported_windows=cases18,
                    not_selected_on_scores=True),
                scores_computed=False,context_cut_mps=cut)
    Path(dest).write_text(json.dumps(output,sort_keys=True,indent=2)+'\n')
    print('sensor',len(g),len(acc),'reference',len(times),'window',per,'contexts',groups,'+18 s',per18,groups18)
if __name__=='__main__':main(*sys.argv[1:])
