"""Synthetic-only smoke fixture for the F149 freeze/score boundary."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

out=Path(sys.argv[1]); out.mkdir(exist_ok=True)
t=np.arange(180,dtype=np.int64)
S=10**9
i=np.arange(180*20,dtype=np.int64)
p=out/"observations.npz"; r=out/"ref_time.npz"; xy=out/"sealed_ref_xy.npz"
np.savez(p,fix_ns=t*S,fix_xy_m=np.c_[1.2*t,np.sin(t/30)],
         imu_ns=i*(S//20),imu_xyz_mps2=np.c_[np.sin(i*.4),np.cos(i*.4),9.81+np.sin(i*.1)*.4])
np.savez(r,ref_ns=t*S,valid=np.ones(len(t),dtype=bool))
np.savez(xy,ref_xy_m=np.c_[1.2*t+np.sin(t/5),np.sin(t/30)])
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
(out/"manifest.json").write_text(json.dumps(dict(kind="synthetic_smoke",walk_id="fixture_only",
    producer_run="generated deterministic fixture",split_evidence="not a physical walk",
    clock_evidence="shared simulated nanosecond clock",frame_evidence="same simulated metre plane",
    native_npz_sha256=sha(p),reference_time_npz_sha256=sha(r),reference_xy_sha256=sha(xy)))+"\n")
