"""Same-acquisition endpoint-reference audit. Does not fit or score a model."""
import argparse, csv, hashlib, json
from pathlib import Path

import numpy as np

from pmsd.tampere import brackets
from scripts.pmsd_tampere_shared_support import S4, audit, members
from scripts.vienna_score import nearest

DEV = ("pixel", "oneplus")
METHODS = ("fixed_grid", "matched_fix_times")

def point(t, ref, xyz, qual):
    q = brackets(ref, int(t), 1_250_000_000)
    if q is None:
        return None
    i, j = q
    if qual[i, 0] != 1 or qual[j, 0] != 1:
        return None
    if i == j:
        return xyz[i]
    return xyz[i] + (xyz[j] - xyz[i]) * ((int(t)-int(ref[i]))/(int(ref[j])-int(ref[i])))

def geom(grid, panels, devices, rt, rp, qual):
    ts = (grid.start_ns, grid.end_ns)
    rt0, rt1 = (point(t, rt, rp, qual) for t in ts)
    result = {}
    for d in DEV:
        times, xy, *_ = devices[d]
        i, j = (nearest(times, t) for t in ts)
        assert i is not None and j is not None
        u = panels[d][-2]
        knots = ((rt0, rt1), tuple(point(int(times[k]), rt, rp, qual) for k in (i, j)))
        result[d] = {}
        for name, (left, right) in zip(METHODS, knots):
            if left is not None and right is not None:
                off0, off1 = xy[i] - left, xy[j] - right
                center = (off0 + off1) / 2
                result[d][name] = (float(center @ u), float(np.linalg.norm(center)),
                                   float(off0 @ u), float(off1 @ u))
    return result

def q(a):
    return list(map(float, np.quantile(a, [0, 0.5, 1]))) if len(a) else None

def summarize(ge, mode):
    overlap = [r for r in ge if all(mode in r[d] for d in DEV)]
    return {
        "per_phone_n": {d: sum(mode in r[d] for r in ge) for d in DEV},
        "both_phone_n": len(overlap),
        "same_window_min_median_max_m": {
            d: {k: q([r[d][mode][i] for r in overlap]) for i, k in enumerate(
                ("signed_center_along", "center_magnitude", "start_along", "end_along"))}
            for d in DEV},
        "paired_oneplus_minus_pixel_along_min_median_max_m":
            q([r["oneplus"][mode][0] - r["pixel"][mode][0] for r in overlap]),
    }

def main():
    pa = argparse.ArgumentParser()
    pa.add_argument("raw", type=Path)
    pa.add_argument("previous_aggregate", type=Path)
    pa.add_argument("--published", type=Path,
                    default=Path("results/pmsd_tampere_shared_support.json"))
    a = pa.parse_args()
    frozen = json.loads(a.published.read_text())
    paths = set(members(S4).values())
    checks = [x for x in frozen["manifest"]["member_checks"] if x["path"] in paths]
    assert {x["path"] for x in checks} == paths and len(checks) == 3
    for rec in checks:
        f = a.raw / rec["path"]
        assert hashlib.file_digest(f.open("rb"), "sha256").hexdigest() == rec["sha256"]
    ge = []
    counts = audit(a.raw, S4, collect_reveal_hook=lambda *args: ge.append(geom(*args)))
    assert counts == frozen["walks"][S4] and len(ge) == 13
    with a.previous_aggregate.open(newline="") as f:
        anchors = [r for r in csv.DictReader(f) if r["test_panel"] in
                   {S4+"/"+d for d in DEV}]
    assert len(anchors) == 12*2*2*2
    assert len({tuple(r[k] for k in ("seed", "architecture", "recipe",
                                     "test_panel", "paired_sign", "arm")) for r in anchors}) == len(anchors)
    assert all(int(r["test_windows"]) == 13 and float(r["old_coverage_fraction"]) == 1
               and float(r["extended_coverage_fraction"]) == 1 for r in anchors)
    print(json.dumps({"scope": "Frozen S4 negative-control diagnostic; no score or pad changes.",
                      "manifests_sha256_verified_n": len(checks), "frozen_windows_n": len(ge),
                      "archived_all_covered_aggregate_rows_n": len(anchors),
                      "endpoint_diagnostics": {mode: summarize(ge, mode) for mode in METHODS}},
                     allow_nan=False, indent=2))
if __name__ == "__main__":
    main()
