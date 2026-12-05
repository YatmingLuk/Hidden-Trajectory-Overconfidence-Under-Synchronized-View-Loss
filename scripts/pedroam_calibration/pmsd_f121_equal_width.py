"""Post-score descriptive width-allocation diagnostic: fixed total width on the new walk."""
import argparse,json
from pathlib import Path
import numpy as np
from scripts.pedroam_calibration import pmsd_f121_am_replication as x
from scripts.pedroam_calibration.pmsd_f116_whole_walk import anchor_record,var
from scripts.pedroam_calibration.pmsd_f120_center_width import metrics

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path);p.add_argument("base",type=Path)
    p.add_argument("registration",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    assert x.sha(a.base)==x.BASE_LOCK
    assert x.sha(a.registration)=="7e8a1e440bda8f0589d000a7dfcd8aa635e138e4d41128df9b3e13c418aaa82b"
    lock=json.loads(a.registration.read_text());assert x.sha(a.archive)==lock["archive_sha256"]
    ids,cnt,meta,data=x.inspect(a.archive,True)
    assert x.f120.mask_sha(ids)==lock["mask_input_sha"] and cnt==lock["counts"] and meta==lock["input"]
    params=json.loads(a.base.read_text())["params"]
    g,pe,q,r,rp,v,_=data
    branches={k:[anchor_record(z,g,pe,q,r,rp,v,k) for z in ids] for k in x.SHIFTS}
    ind=[i for i in range(len(ids)) if all(z[i] is not None for z in branches.values())]
    assert len(ind)==len(ids)
    out={}
    for k,rr in branches.items():
        X=np.asarray([rr[i] for i in ind]);h=np.sqrt(var(X,params["challenger"]))*params["challenger_q"]
        const=np.full(len(h),h.mean())
        assert np.isclose(const.sum(),h.sum(),rtol=0,atol=1e-12)
        # Equal mean width, either assign the same half-width to all windows
        # or circularly shift the unchanged quality width vector.
        cyc=[metrics(X[:,0],np.roll(h,j)) for j in range(1,len(h))]
        out[str(k/1e9)]=dict(quality=metrics(X[:,0],h),constant=metrics(X[:,0],const),
            rotations_all_scores=[v0["interval_score"] for v0 in cyc], rotations_all_cover=[v0["coverage"] for v0 in cyc],
            quality_width_range_m=[float(2*h.min()),float(2*h.max())])
    x.dump({"scope":"post-score explanatory width allocation only, no parameter fit or promotion",
            "session":x.SESSION,"n":len(ind),"timing_sensitivity_seconds":out},a.output)
if __name__=="__main__":main()
