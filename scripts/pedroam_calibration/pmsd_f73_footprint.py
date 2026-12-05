"""Project the common ground footprint, with positive depth and image margins."""
import argparse
import json
from pathlib import Path
import numpy as np

from scripts.pedroam_calibration.pmsd_f70_optical_score import homography
from scripts.pedroam_calibration.pmsd_f71_reference_fusion import matrix, area

CAMERAS = ('C1', 'C3', 'C4', 'C6')
SIZE = (1920, 1080)
BOUNDS = ((-3, -9), (9, 27))


def clip(poly, line):
    """Clip polygon by line dot [x,y,1] >= 0."""
    out = []
    for p, q in zip(poly[-1:] + poly[:-1], poly):
        a, b = line[:2] @ p + line[2], line[:2] @ q + line[2]
        if (a < 0) != (b < 0):
            out.append(p + (q - p) * (a / (a - b)))
        if b >= 0:
            out.append(q)
    return out


def plane(matrices, margin):
    (x, y), (u, v) = BOUNDS
    p = list(map(np.array, ((x,y), (u,y), (u,v), (x,v))))
    for a, b, z in matrices:
        for line in (z-[0,0,1e-6], a-margin*z, (SIZE[0]-margin)*z-a,
                     b-margin*z, (SIZE[1]-margin)*z-b):
            p = clip(p, line)
    return p


def run(H):
    domains = {}
    for margin in (0, 24, 48):
        row = {}
        for key, cams in (('inputs', CAMERAS[:2]), ('references', CAMERAS[2:]), ('all', CAMERAS)):
            p = plane([np.asarray(H[c]) for c in cams], margin)
            row[key] = {'polygon_m': [q.tolist() for q in p], 'area_m2': area(p)}
            if len(p):
                for c in cams:
                    xy = np.asarray(H[c]) @ np.c_[p, np.ones(len(p))].T
                    assert (xy[2] > 0).all()
                    uv = xy[:2] / xy[2]
                    assert (uv >= margin-1e-6).all() and (uv <= np.array(SIZE)[:,None]-margin+1e-6).all()
        domains[str(margin)] = row
    return domains


if __name__ == '__main__':
    ps = argparse.ArgumentParser()
    src = ps.add_mutually_exclusive_group(required=True)
    src.add_argument('--calibrations',type=Path,help='Dataset directory containing calibrations/')
    src.add_argument('--matrix-fixture',type=Path)
    ps.add_argument('--output',type=Path,required=True)
    args = ps.parse_args()
    if args.calibrations:
        H = {c:(homography(args.calibrations,c) if c in CAMERAS[:2] else matrix(args.calibrations,c)).tolist()
             for c in CAMERAS}
    else:
        H = json.loads(args.matrix_fixture.read_text())['ground_to_image']
    args.output.write_text(json.dumps(dict(ground_to_image=H, bounds_m=BOUNDS, image_size_px=SIZE, domains=run(H)),indent=2)+'\n')
