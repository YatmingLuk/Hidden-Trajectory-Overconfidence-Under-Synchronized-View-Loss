"""Count handheld-endpoint and exact-mask support independently of reference CRS."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.design import Grid, block, offsets
from pmsd.uliss import SEC, imu_records, position_records, read_numeric, ref_value
from scripts.vienna_score import cells, ecef, nearest


def preflight(root):
    by_track = {}
    for ref in sorted(root.glob("S*/TEST_*/ground_truth/gt_trajectory.csv")):
        loc = ref.parents[1]
        r = read_numeric(ref, 3)
        a = imu_records(read_numeric(loc/"raw_measurement/acceleration.csv", 5))
        pos, _, _ = position_records(loc/"raw_measurement/gnss.ubx")
        gt = np.rint(r[:,0]*SEC).astype(np.int64)
        g = np.array(sorted(pos),dtype=np.int64)
        gp = ecef(np.array([[pos[t][0], pos[t][1], 0.] for t in g]))
        start=max(gt[0],g[0],a[0])
        stop=min(gt[-1],g[-1],a[-1])
        c=Counter()
        for s in range((int(start)//SEC+41)*SEC,int(stop)-24*SEC+1,24*SEC):
            end=s+24*SEC
            grid=Grid(s,end,SEC)
            c["attempted"]+=1
            # Availability only: reference-free handset inputs; reference shape
            # is never used to choose a transform or tune a clock.
            xyz=[ref_value(gt,r[:,1:],t,SEC//2)[0] for t in (s,s+12*SEC,end)]
            if any(v is None for v in xyz):
                c["reference_bracket_unavailable"]+=1
                continue
            if np.linalg.norm(xyz[0]-xyz[-1])>=2:
                c["reference_native_units_chord_ge_2"]+=1
            i,j=nearest(g,s),nearest(g,end)
            if i is None or j is None:
                c["endpoint_unavailable"]+=1
                continue
            assert not (grid.index(g[i]) in grid.domain or grid.index(g[j]) in grid.domain)
            if np.linalg.norm(gp[i]-gp[j])<2:
                c["handheld_chord_below_2m"]+=1
                continue
            av,bv=cells(g,g,grid),cells(a,a,grid)
            if not len(av[grid.q]) or not len(bv[grid.q]):
                c["target_naturally_missing"]+=1
                continue
            sh=offsets(grid,block(grid,10),{k:[()]*len(x) for k,x in bv.items()})
            if not sh:
                c["no_exact_shift"]+=1
                continue
            c["handheld_endpoint_and_exact_mask"]+=1
            c["both_signs"]+=int(min(sh)<0<max(sh))
            # Diagnostic reproduces R03, not a claim of CRS validation.
            c["also_r03_reference_chord_gate"]+=int(np.linalg.norm(xyz[0]-xyz[-1])>=2)
        by_track[loc.name] = dict(c)
    if len(by_track)!=6:
        raise ValueError("expected six ULISS tracks")
    return dict(tracks=by_track, total=dict(sum((Counter(x) for x in by_track.values()),Counter())))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--readme",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    result=preflight(a.root)
    result.update({n+"_sha256":hashlib.sha256(getattr(a,n).read_bytes()).hexdigest()
                   for n in ("archive","readme")})
    result["scope"]="Temporal and handheld geometry preflight, not target scoring"
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
