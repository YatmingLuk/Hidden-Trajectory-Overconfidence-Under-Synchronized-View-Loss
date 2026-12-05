"""F63: independent recomputation of the F62 frozen-pad clock stress."""
import argparse
import json
from pathlib import Path

import numpy as np

from pmsd.tampere import NS
from scripts.pedroam_calibration.pmsd_f62_vienna_replay import (
    PHONE, REF, digest, extract, gnsslogger, panel, qualify_clock, rtk,
)

BASE = Path(__file__).resolve().parents[2]
F62 = BASE / "results/pedroam_calibration/F62_vienna_replay.json"
CLOCKS = ("nominal_robust_subset", "rover_label_minus_1s", "rover_label_plus_1s")
ARMS = ("earlier", "later", "sparse")
RECIPES = ("continuous_only", "three_arm")
PADS = ("raw", "s1", "s1_p04")
COVERAGE, WIDTH, MAE, SCORE = range(4)


def run(archive, raw):
    previous = json.loads(F62.read_text())
    assert previous["member_sha256"] == extract(archive, raw)
    gps = gnsslogger(raw / PHONE)[0]
    local = rtk(raw / REF)[0]
    ts, clock = qualify_clock(gps, local)
    # Every midpoint and test shift is integer seconds; in the common subset
    # the 3 exact samples all passed the fixed-role gate. Thus the projected
    # target interpolates piecewise linearly across exactly two segments.
    assert np.all(np.diff(ts[clock][0]) == NS)
    assert np.all(ts[clock][0] % NS == 0)
    rows, qa = panel(raw)
    assert qa["counts"] == previous["support"]["counts"]
    common = [r for r in rows if len(r[2]) == 3]
    smallest = min(1/(6*len(common)*sum((k < 0 if side=="earlier" else k > 0) for k in row[0]))
                   for row in common for side in ("earlier","later"))
    assert smallest > 1e-6
    tab = previous["scores"]["mean_over_fits"]
    summary = {}
    for clock in CLOCKS:
        summary[clock] = {}
        for pad in PADS:
            pairs = [tab[f"{clock}/{pad}/{recipe}/{arm}"] for recipe in RECIPES for arm in ARMS]
            assert all(v["windows"]==len(common) for v in pairs)
            vs = [v[k] for k in ("sync","alternative") for v in pairs]
            summary[clock][pad] = dict(
                coverage_range=[min(x[COVERAGE] for x in vs),max(x[COVERAGE] for x in vs)],
                width_range_m=[min(x[WIDTH] for x in vs),max(x[WIDTH] for x in vs)],
            )
    differences = {}
    for recipe in RECIPES:
        widths = []
        for clock in CLOCKS:
            for arm in ARMS:
                old = tab[f"{clock}/s1/{recipe}/{arm}"]
                new = tab[f"{clock}/s1_p04/{recipe}/{arm}"]
                for k in ("sync","alternative"):
                    a,b = old[k],new[k]
                    assert a[COVERAGE]==b[COVERAGE]==1
                    assert a[WIDTH]==a[SCORE] and b[WIDTH]==b[SCORE] and a[MAE]==b[MAE]
                    widths.append(round(a[WIDTH]-b[WIDTH],6))
        assert max(widths)-min(widths) <= 2e-6
        differences[recipe] = round(float(np.mean(widths)),5)
    return dict(f62_sha256=digest(F62), archived_walks=1, archived_windows=len(rows),
                common_windows=len(common), reference_epoch_spacing_s=1,
                smallest_positive_score_weight=smallest,
                coverage_and_width_by_branch=summary,
                reduction_in_width_and_proper_score_m=differences,
                all_targets_covered_for_every_constant_reference_label_shift_from_minus_1_to_plus_1_s={
                    "s1":True,"s1_p04":True},
                interpretation="Label-only stress with linear fixed-reference interpolation; not a verified bound on clock error.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("archive","raw","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.archive,a.raw),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
