"""VECtor corner-slow native timing overlap, without reading pose coordinates."""
import argparse,hashlib,json
from decimal import Decimal
from pathlib import Path
import numpy as np

def t(path):
    a=[]
    with path.open() as f:
        for l in f:
            if l.startswith("#") or not l.strip():continue
            a.append(int(Decimal(l.split(maxsplit=1)[0])*10**9))
    x=np.asarray(a,dtype=np.int64)
    assert np.all(np.diff(x)>0)
    return x

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("imu",type=Path);p.add_argument("mocap",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    g,r=t(a.imu),t(a.mocap)
    i=np.searchsorted(r,g).clip(1,len(r)-1)
    near=np.minimum(abs(g-r[i-1]),abs(g-r[i]))
    k=(g>=r[0])&(g<=r[-1])
    data=dict(source="VECtor corner_slow1.synced",file_hashes={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in (a.imu,a.mocap)},
        imu_rows=len(g),mocap_rows=len(r),imu_inside_mocap_span=int(k.sum()),
        common_duration_s=float((min(g[-1],r[-1])-max(g[0],r[0]))/1e9),
        overlapping_imu_nearest_mocap_ms=(np.percentile(near[k],[50,95,100])/1e6).tolist(),
        scope="timestamp overlap only; no sensor-based cue extracted, no reference positions parsed")
    a.output.write_text(json.dumps(data,separators=(",",":"),sort_keys=True)+"\n")
if __name__=="__main__":main()
