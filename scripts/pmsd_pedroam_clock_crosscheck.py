"""Diagnose app clock agreement using uniquely shared phone fixes only."""
import argparse,csv,io,json,zipfile
from collections import defaultdict
from decimal import Decimal as D
import numpy as np

def summarize(x):
    if not x:return None
    return {"n":len(x),"signed_ms_p05_p50_p95":np.quantile(x,[.05,.5,.95]).tolist(),
            "absolute_ms_p95_max":np.quantile(np.abs(x),[.95,1]).tolist()}
def key(lat,lon,digits):
    return tuple(round(float(x)*10**digits) for x in (lat,lon))
def load(archive,p,provider,digits):
    ga=defaultdict(list);la=defaultdict(list)
    la_anchors=[];b_anchors=[];gpos=[];lpos=[]
    def open_txt(z,n):
        return io.TextIOWrapper(z.open(n),encoding="utf-8-sig",newline="")
    with zipfile.ZipFile(archive) as z:
        n,=[n for n in z.namelist() if n.startswith("phones/"+p+"/gnsslogger/") and n.endswith(".txt")]
        hdr={}
        with open_txt(z,n) as f:
            for row in csv.reader(f):
                if not row:continue
                if row[0]=="# Fix":
                    hdr={k:i for i,k in enumerate(row)}
                if row[0]=="Fix":
                    x=lambda k:row[hdr[k]]
                    if x("Provider").lower()==provider and x("MockLocation")=="0":
                        t=int(x("UnixTimeMillis"))*10**6
                        v=float(x("LatitudeDegrees")),float(x("LongitudeDegrees"))
                        ga[key(*v,digits)].append(t)
                        gpos.append((t,*v))
        for kind,anchors in (("Location",la_anchors),("AccelerometerUncalibrated",b_anchors)):
            with open_txt(z,"phones/"+p+"/sensorlogger/"+kind+".csv") as f:
                for row in csv.DictReader(f):
                    t=int(row["time"]); e=int(D(row["seconds_elapsed"])*10**9)
                    anchors.append(t-e)
                    if kind=="Location":
                        v=float(row["latitude"]),float(row["longitude"])
                        la[key(*v,digits)].append(t)
                        lpos.append((t,*v))
    unique=[(v[0],la[k][0]) for k,v in ga.items() if len(v)==1 and len(la.get(k,()))==1]
    dd=[(l-g)/1e6 for g,l in unique]
    sa=np.sort(np.array(la_anchors,dtype=np.int64))
    ba=np.sort(np.array(b_anchors,dtype=np.int64))
    gpos.sort();lpos.sort()
    gts=np.array([x[0] for x in gpos],dtype=np.int64)
    xylist=[]; gap=[]
    for t,x,y in lpos:
        j=np.searchsorted(gts,t)
        ii=min(range(max(0,j-1),min(j+1,len(gts))),key=lambda i:abs(int(gts[i])-t))
        dt=abs(int(gts[ii])-t)/1e6
        if dt<=1000:
            _,u,v=gpos[ii]
            if np.isfinite([x,y,u,v]).all():
                gap.append(float(dt))
                xylist.append(float(111195*np.hypot(u-x,(v-y)*np.cos(np.deg2rad(x)))))
    return {"participant_code":p,"utc_nearest_pair_count":len(xylist),
            "utc_nearest_abs_ms_median_and_p95":np.quantile(gap,[.5,.95]).tolist() if gap else None,
            "utc_nearest_position_separation_m_median_and_p95":np.quantile(xylist,[.5,.95]).tolist() if xylist else None,"provider":provider,"decimal_places":digits,"shared_rounded_coordinate_count":len(ga.keys()&la.keys()),"unique_same_rounded_gps_coordinate_count":len(unique),
            "unfiltered_cross_app_time_differences":summarize(dd),
            "same_fix_differences_within_1s":summarize([x for x in dd if abs(x)<=1000]),
            "sensorlogger_location_minus_motion_median_derived_utc_anchor_ms":float(sa[len(sa)//2]-ba[len(ba)//2])/1e6}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive");p.add_argument("participant")
    p.add_argument("--provider",choices=("gps","flp"),default="gps")
    p.add_argument("--digits",type=int,choices=(7,8),default=8)
    a=p.parse_args()
    print(json.dumps(load(a.archive,a.participant,a.provider,a.digits),indent=2,allow_nan=False))
