"""Read only scene 16 GPS and IMU clock support, never a reference trajectory."""
from collections import Counter
import json,math,re,sys
from pathlib import Path
import numpy as np
from pmsd.design import Grid, block, offsets
from pmsd.tampere import NS,xy
from scripts.vienna_score import nearest
from hashlib import file_digest
from metadata import list7z
FIT="582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a"
DUR={3:30,4:30,5:30,6:30,7:30,8:53,9:30,10:26,11:30,12:184,13:228,14:285,15:198,16:311}
def sha(p):
    with open(p,'rb') as f:return file_digest(f,'sha256').hexdigest()
def parse_time(x):
    h,m,s,ms=map(int,x[:4])
    if not (0<=h<=23 and 0<=m<=59 and 0<=s<=59 and 0<=ms<=999):
        raise ValueError(x[:4])
    return (h*3600+m*60+s)*NS+ms*10**6
def records(f):
    with f.open(encoding='utf-8-sig',errors='strict') as h:
        for line in h:
            x=line.rstrip().rstrip(';').split(';')
            if len(x)<4:continue
            try: yield parse_time(x), x
            except ValueError: continue
def scan(gps,imu,cut,visual,coordinate_change_only=False):
    p={}; conflicts=set(); cnt=Counter()
    for t,x in records(gps):
        cnt['gps_timestamp_rows']+=1
        try: ln,la=map(float,x[4:6])
        except ValueError:cnt['bad_gps_numeric']+=1;continue
        if not (-180<ln<180 and -90<la<90) or (la,ln)==(0,0):
            cnt['missing_or_invalid_gps']+=1;continue
        if t in p and p[t]!=(la,ln):
            conflicts.add(t)
        p[t]=(la,ln)
    for t in conflicts:del p[t]
    g=np.array(sorted(p),dtype=np.int64);lla=np.array([p[t] for t in g])
    repeat=np.r_[False,np.all(lla[1:]==lla[:-1],axis=1)]
    n_rows=len(g); n_repeat=int(repeat.sum())
    if coordinate_change_only:g,lla=g[~repeat],lla[~repeat]
    pe=xy(lla,lla[0])
    at=[]
    for t,x in records(imu):
        if len(x)==48:
            try:
                # Author's readme: first 6 payload bytes are raw XYZ acceleration.
                if all(0<=int(q)<=255 for q in x[4:10]):at.append(t)
            except ValueError:continue
    acc=np.array(sorted(at),dtype=np.int64)
    if not len(acc):raise ValueError('no schema-valid acceleration clocks')
    lo=max(g[0],acc[0],visual[0]);hi=min(g[-1],acc[-1],visual[-1]);rows=[]
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        e=s+24*NS;cnt['candidate']+=1
        i,j=nearest(g,s),nearest(g,e)
        if i is None or j is None:
            cnt['missing_native_endpoint']+=1;continue
        cnt['both_native_endpoints']+=1
        v=float(np.linalg.norm(pe[i]-pe[j]))
        if v<2:cnt['short_chord']+=1;continue
        gr=Grid(s,e,NS)
        def count(t,k):
            return int(np.searchsorted(t,s+(k+1)*NS)-np.searchsorted(t,s+k*NS))
        if not count(g,gr.q) or not count(acc,gr.q):
            cnt['missing_native_query_cell']+=1;continue
        z=offsets(gr,block(gr,10),{k:[None]*count(acc,k) for k in gr.domain})
        mag=[k for k in z if k>0 and -k in z]
        if not mag:cnt['no_exact_mirror']+=1;continue
        k=int(np.searchsorted(visual,s+12*NS))
        err=min(abs(int(visual[f])-(s+12*NS)) for f in range(max(0,k-1),min(k+1,len(visual))))
        rows.append(dict(start_after_shared_data_s=(s-lo)/NS,chord_speed_mps=v/24,context=int(v/24>=cut),
                         shift_cells=min(mag),nearest_RGBD_frame_to_query_ms=err/1e6))
    return dict(window_counts=cnt,unique_gps_fixes=len(g),gps_conflicting_timestamps=len(conflicts),
                gps_gap_p50_ms=float(np.median(np.diff(g)))/1e6,gps_gap_max_ms=int(np.max(np.diff(g)))//10**6,
                unique_imu_times=len(np.unique(acc)),imu_rows=len(acc),shared_input_span_s=(hi-lo)/NS,
                pre_sensitivity_gps_times=n_rows,adjacent_repeated_coordinate_fixes=n_repeat,
                input_eligible_contexts=[sum(row['context']==i for row in rows) for i in [0,1]],input_eligible_windows=rows)
def main(scene,root,archive,fit,out):
    assert sha(fit)==FIT
    cut=json.loads(Path(fit).read_text())['fit']['context_cut']
    root=Path(root)
    p=root/'GPSData.txt';m=root/'IMUData_raw_sensor_44_bytes.txt'
    companion=root/('IMUData.txt' if int(scene)==16 else 'IMUDatafilter.txt')
    decoded_times={t for t,_ in records(companion)}
    raw_times={t for t,_ in records(m)}
    views={'color':set(),'depth':set()}
    for name,_ in list7z(archive):
        match=re.search(r'(Color|Depth)_(\d+)_(\d+)_(\d+)_(\d+)\.png$',name,re.I)
        if match:
            view,*t=match.groups();views[view.lower()].add(parse_time(t))
    visual=np.array(sorted(views['color']&views['depth']),dtype=np.int64)
    assert len(visual)>0
    data=dict(doi="10.7910/DVN/UYFPKM",scene=int(scene),archive_reference_released=False,
              reference_coordinates_read=False,probability_scores_computed=False,context_cut_mps=cut,
              nominal_duration_ceiling={k:max(0,(v-30)//24) for k,v in DUR.items()},
              member_sha256={q.name:sha(q) for q in root.glob('*.txt')},
              raw_decoded_timestamp_intersection=len(raw_times & decoded_times),
              raw_only_timestamps=len(raw_times-decoded_times),decoded_only_timestamps=len(decoded_times-raw_times),
              RGBD_shared_filename_timestamps=len(visual),RGBD_filename_time_span_s=(visual[-1]-visual[0])/NS,
              input=scan(p,m,cut,visual),coordinate_change_sensitivity=scan(p,m,cut,visual,True))
    Path(out).write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
    print(scene,data['input']['window_counts'],data['input']['input_eligible_contexts'],
          data['coordinate_change_sensitivity']['input_eligible_contexts'])
if __name__=='__main__':main(*sys.argv[1:])
