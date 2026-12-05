"""Repeat F80 on a second EPFL Terrace walk and keep both signed shifts."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scripts.pedroam_calibration.pmsd_f70_optical_score import score_fixture
from scripts.pedroam_calibration.pmsd_f80_terrace import Cam

FRAMES = list(range(500,581,10))
A, B, REFERENCE = 0, 2, (1,3)


def run(root, marks):
    with ZipFile(root/'tsai.zip') as f:
        cams=[Cam(f.open(f'terrace-tsai-c{i}.xml')) for i in range(4)]
    a,b=({f//2:cams[i].ground(marks['input'][str(i)][str(f)])/1000 for f in FRAMES}
         for i in (A,B))
    s,t,e=[f//2 for f in (500,540,580)]
    start=(a[s]+b[s])/2
    chord=(a[e]+b[e])/2-start
    length=float(np.linalg.norm(chord))
    direction=chord/length
    along=lambda p:float((p-start)@direction)
    ref={}
    for i in REFERENCE:
        x,y,X,Y=marks['reference'][str(i)]
        xy=[along(cams[i].ground(p)/1000) for p in product((x,X),(y,Y))]
        ref[str(i)]=[min(xy),max(xy)]
    lo=min(v[0] for v in ref.values())
    hi=max(v[1] for v in ref.values())
    lock=dict(endpoints=[s,e],target=t,sync_hide=list(range(t-10,t+11,5)),
              signed_index_shifts=[-1,1],half_width_m=.4)
    r=score_fixture(dict(chord_m=length,input_A_along_m={f:along(x) for f,x in a.items()},
                         input_B_along_m={f:along(x) for f,x in b.items()}, lock=lock,
                         target_ranges_m={'heldout_camera_envelope':(lo,hi),
                                          'envelope_plus_0p30m':(lo-.30,hi+.30)},
                         matching_view_distances_m=[float(np.linalg.norm(a[f]-b[f])) for f in a]))
    r['scope']='One different Terrace walker; C1 and C3 target marks withheld.'
    r['sensitivities']='0.30 m along-chord expansion is a stress, not measured calibration error.'
    r['inputs_observed_frames']={k:[2*f for f in v] for k,v in r['inputs_observed_frames'].items()}
    for a in r['arms'].values():
        for k in ('A_used','B_used'):
            a[k]=[2*f for f in a[k]]
    sync=r['arms']['0']['median_m']
    end=r['endpoint_only_median_m']
    roots={k:{'against_sync':(a['median_m']+sync)/2,
              'against_endpoint':(a['median_m']+end)/2}
           for k,a in r['arms'].items() if k!='0'}
    return dict(input_roles={'A':A,'B':B,'reference':REFERENCE},
                archive_sha256={p.name:sha256(p.read_bytes()).hexdigest()
                                for p in [root/'tsai.zip',*(root/f'ext{i}.avi' for i in range(4))]},
                reference_chord_spans_m=ref, point_error_crossings_m=roots,
                scores=r)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('archive','marks','output'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.archive,json.loads(a.marks.read_text())),indent=2,allow_nan=False)+'\n')
