"""D05: propagate joint endpoint/clock changes through the production mask primitives.

Deterministic synthetic inputs and a transparent fixed test predictor. No field
scores and no claim about the trained predictor. Times are integer nanoseconds
when entering the mask code; the fixture uses exactly representable quarter
seconds. The toy predictor intentionally makes the stale-cache error visible.
"""
import argparse
import json
from math import hypot, cos
from pathlib import Path

from pmsd.design import Grid, bin_stream, block, budget, offsets, payload, paired_score

NS = 10**9


def xy(t):
    return t, 0.2 * t + 0.6 * cos(t / 3)


def fixture(start=0, end=24, clock_origin=0, pose=lambda x, y: (x, y),
            reference_error=0, relative_event_clock=0):
    # The physical scene follows x=t. Start/end are the actual crossing times
    # on two transverse x=constant lines in this coordinate system.
    t0, t1 = start + relative_event_clock, end + relative_event_clock
    a, b = int((t0 + clock_origin) * NS), int((t1 + clock_origin) * NS)
    grid = Grid(a, b, NS)
    tstar = (t0 + t1) / 2
    p0, p1 = pose(*xy(start)), pose(*xy(end))
    dx, dy = (p1[0] - p0[0], p1[1] - p0[1])
    ll = hypot(dx, dy)

    def project(p):
        return ((p[0]-p0[0])*dx + (p[1]-p0[1])*dy) / ll

    def stamp(t):
        return int((t + clock_origin)*NS)

    times = [i / 4 for i in range(-4, 109)]
    aa = bin_stream(grid, ((stamp(t), (
        project(pose(*xy(t))) + .3*cos(.71*t) - (t-t0)/(t1-t0)*ll,
    )) for t in times), 1)
    # One missing B observation. Moving the grid shifts its deletion-cell index.
    bb_raw = bin_stream(grid, ((stamp(t), (1.5 + cos(.37*t),))
                               for t in times if t != 8.25), 1)
    w = block(grid, 10)
    ss = {k:v for k,v in offsets(grid, w, bb_raw).items()}
    bb = {j: ([(max(z[0] for z in s)-min(z[0] for z in s),)] if s else [])
          for j,s in bb_raw.items()}
    arms = {}
    for k,(v,exchange) in {0:(w,0),**ss}.items():
        raw,occupied = budget(bb_raw,v)
        assert (raw,occupied) == budget(bb_raw,w)
        assert grid.q in w and grid.q in v
        rows = payload(grid,aa,bb,w,v,1,1)
        assert not rows[grid.domain.index(grid.q)][2]
        assert not rows[grid.domain.index(grid.q)][3]
        # Use only retained current-arm features; no target in the input.
        assert all(r[0] == s[0] and r[2] == s[2] for r,s in
                   zip(rows,payload(grid,aa,bb,w,w,1,1)))
        arms[k] = dict(mask=list(v), exchange=exchange,
                       deleted_rows=raw, deleted_occupied_cells=occupied, rows=rows)
    return dict(a=a,b=b,midpoint_ns=(a+b)//2,midpoint_physical_s=tstar,
                physical_endpoint_xy=[p0,p1],target_cell=grid.q,a_mask=list(w),
                label_m=project(pose(*xy(tstar)))-ll/2+reference_error,arms=arms)


def forward(rows):
    # Fixed, outcome-independent sensitivity witness, not an estimated model.
    center = sum((i+1)*(r[0]+r[1]) for i,r in enumerate(rows))/len(rows)**2
    return (center-.25, center, center+.25)


def run():
    base = fixture()
    cases = {
        "reference_only": (fixture(reference_error=.20), "label_only"),
        "rigid_origin_control": (
            fixture(clock_origin=1000,pose=lambda x,y:(12-y,-5+x)), "invariant"),
        "reanchored_relative_clock": (fixture(relative_event_clock=.5), "reforward"),
        "entry_line_displaced": (fixture(start=.5), "reforward"),
    }
    answer = {}
    for name,(branch,intent) in cases.items():
        s0,s1 = set(base["arms"])-{0},set(branch["arms"])-{0}
        common=sorted(s0&s1)
        if intent != "reforward":
            assert s0 == s1
        pairs={}
        for k in [0,*common]:
            r0,r1=base["arms"][k]["rows"],branch["arms"][k]["rows"]
            same=max(abs(v-w) for aa,bb in zip(r0,r1) for v,w in zip(aa,bb))
            assert (same < 1e-12) == (intent != "reforward")
            p0,p1=forward(r0),forward(r1)
            pairs[k]=dict(payload_max_abs_difference=same,
                          baseline_prediction_m=p0,
                          branch_prediction_m=p1 if intent=="reforward" else p0,
                          fresh_scores=paired_score(p1,branch["label_m"]),
                          stale_scores=paired_score(p0,branch["label_m"]))
        if intent=="reforward":
            assert abs(pairs[0]["fresh_scores"][2]-pairs[0]["stale_scores"][2]) > 1e-4
        answer[name]=dict(action=intent,base_offsets=sorted(s0),branch_offsets=sorted(s1),
                          common_offsets=common, lost_offsets=sorted(s0-s1),
                          added_offsets=sorted(s1-s0), arm_diagnostics=pairs,
                          branch={k:v for k,v in branch.items() if k!="arms"},
                          branch_arm_budgets={k:{a:b for a,b in v.items() if a!="rows"}
                                              for k,v in branch["arms"].items()})
    clock=answer["reanchored_relative_clock"]
    assert clock["lost_offsets"] and 1 not in clock["branch_offsets"]
    assert clock["branch"]["physical_endpoint_xy"] == base["physical_endpoint_xy"]
    assert clock["branch"]["b"]-clock["branch"]["a"] == base["b"]-base["a"]
    assert clock["branch"]["midpoint_ns"]-base["midpoint_ns"] == NS//2
    assert answer["rigid_origin_control"]["branch"]["label_m"] == base["label_m"]
    assert answer["reference_only"]["branch"]["label_m"] != base["label_m"]
    assert answer["entry_line_displaced"]["branch"]["target_cell"] != base["target_cell"]
    return dict(scope="synthetic protocol witness only, no measured metro trips",
                score_columns=["covered","width_m","absolute_error_m","interval_score_m"],
                base={k:v for k,v in base.items() if k!="arms"},
                base_arm_budgets={k:{a:b for a,b in v.items() if a!="rows"}
                                  for k,v in base["arms"].items()},
                cases=answer)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.parse_args().out.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
