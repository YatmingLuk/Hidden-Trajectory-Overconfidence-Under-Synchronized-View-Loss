"""Aggregate-only audit: independent wheel distance eligibility, not XY scoring."""
import argparse
from collections import Counter
import hashlib
from itertools import combinations
import json
from pathlib import Path
import zipfile

import numpy as np

from pmsd.design import Grid, block, offsets
from scripts.dryad_walking_gaps import APPS, EXPECTED, README, InvalidEvent, bring_to_clock, rows, view

SHIFTS = (-1000, 0, 1000)


def wheel(z, path):
    try:
        v = np.array([(float(r["ms"]), float(r["distance"])) for r in rows(z, path)])
    except KeyError:
        return "missing_or_schema", None
    except (ValueError, TypeError):
        return "unparseable", None
    if len(v) < 2 or not np.isfinite(v).all():
        return "short_or_nonfinite", None
    t, d = v.T
    if np.any(np.diff(t) <= 0):
        return "timestamp_not_strict", v
    if np.any(np.diff(d) <= 0):
        return "distance_not_strict", v
    if not np.allclose(np.diff(d), 1, atol=1e-6, rtol=0):
        return "nonmeter_increment", v
    return "strict_meter_trace", v


def near_copy(x, y):
    """Common contiguous event sequence after an index shift and origin rebase."""
    n, m = len(x), len(y)
    minimum = max(20, (9*n+9)//10, (9*m+9)//10)
    for k in range(minimum-m, n-minimum+1):
        i, j = max(k, 0), max(-k, 0)
        nn = min(n-i, m-j)
        if nn < minimum:
            continue
        d = x[i:i+nn] - y[j:j+nn]
        if np.ptp(d[:, 0]) <= 100 and np.ptp(d[:, 1]) <= 2e-6:
            return True  # minimax constant time shift leaves <= 50 ms residual
    return False


def duplicate_summary(refs):
    labels = {key: {key} for key in refs}
    c = Counter()
    for (kx, x), (ky, y) in combinations(refs.items(), 2):
        if not near_copy(x, y):
            continue
        ex = np.array_equal(x, y)
        c["exact_pairs" if ex else "near_only_pairs"] += 1
        c["cross_person_pairs"] += kx[0] != ky[0]
        group = labels[kx] | labels[ky]
        for k in group:
            labels[k] = group
    groups = {frozenset(g) for g in labels.values() if len(g) > 1}
    return (dict(c, multi_trace_components=len(groups), grouped_traces=sum(map(len, groups)),
                 component_sizes=sorted(map(len, groups))),
            set().union(*groups))


def bracket(v, q, shift):
    t, d = v.T
    target = q - shift
    j = np.searchsorted(t, target)
    if j < len(t) and t[j] == target:
        return (d[j], d[j])
    if not 0 < j < len(t) or max(target - t[j-1], t[j] - target) > 1500:
        return None
    return (d[j-1], d[j])


def sensor_clock(z, m):
    app = m["smartphone app"]
    if app not in APPS:
        return None
    if not all(m[k].lower() == "true" for k in ("hasGNSS", "hasMotion")):
        return None
    try:
        lo, hi, g, a, gs, ass = view(z, m)
    except InvalidEvent:
        return None
    if min(len(g), len(a)) < 2 or gs["reversal"] or ass["reversal"]:
        return None
    g = bring_to_clock(g, APPS[app], lo)
    if np.min(np.abs(g - lo)) > 100 or a[0] > lo + 1000 or a[-1] < hi - 1000:
        return None
    if any(len(np.unique(np.diff(t))) <= 1 for t in (g, a)):
        return None
    begin, end = max(lo, g[0], a[0])+1, min(hi, g[-1], a[-1])
    if end-begin < 1000:
        return None
    return begin, end, g, a


def visit_windows(clock, v):
    begin, end, g, a = clock
    for t in range(begin, end-23999, 24000):
        grid = Grid(t, t+24000, 1000)
        counts = lambda seq: np.searchsorted(seq, t+1000*np.arange(1,24))
        gc, ac = counts(g), counts(a)
        aa = dict(zip(grid.domain, (range(x) for x in np.diff(ac))))
        support = ()
        if gc[12] > gc[11] and aa[grid.q]:
            ks = offsets(grid, block(grid, 10), aa)
            support = tuple(sorted(set(-1 if k<0 else 1 for k in ks)))
        triples = [tuple(bracket(v,t+k,s) for k in (0,12000,24000)) for s in SHIFTS]
        yield support, triples


def audit(z):
    md = [m for m in rows(z, "data/metadata_tracks.csv") if m["gt_type"] == "continuous"]
    refs, meta = {}, {}
    counts, diagnoses = Counter(), Counter()
    people, perapp = {}, {}
    def incr(label, key, m):
        counts[label] += 1
        people.setdefault(label, set()).add(key[0])
        perapp.setdefault(m["smartphone app"], Counter())[label] += 1

    for m in md:
        key = m["subject"], m["testName"]
        if key in meta:
            raise ValueError("duplicate metadata")
        meta[key] = m
        incr("continuous_flag", key, m)
        root = f"data/subject_{int(key[0])}/{key[1]}/"
        status, v = wheel(z, root+"reference_cont_distance.csv")
        diagnoses[status] += 1
        if v is not None:
            incr("parsed_finite_reference", key, m)
        if status == "strict_meter_trace":
            refs[key] = v
            incr("strict_meter_trace", key, m)
    dup, grouped = duplicate_summary(refs)
    win = Counter()
    wd = Counter()
    support_people = {}
    def hit(label, key):
        win[label] += 1
        support_people.setdefault(label,set()).add(key[0])
    for key, m in meta.items():
        if all(m[k].lower() == "true" for k in ("hasGNSS", "hasMotion")):
            incr("both_view_flags", key, m)
        clock = sensor_clock(z, m)
        if clock is None:
            continue
        incr("both_view_clock_admissible", key, m)
        if key not in refs:
            continue
        incr("clock_and_strict_reference", key, m)
        if key not in grouped:
            incr("clock_and_strict_not_detected_shared", key, m)
        if clock[1]-clock[0] >= 24000:
            incr("with_disjoint_24s_denom", key, m)
        for sign, triples in visit_windows(clock, refs[key]):
            hit("technical_24s", key)
            for s, triple in zip(SHIFTS, triples):
                if all(x is not None for x in triple):
                    hit(f"three_brackets_{s}", key)
            nominal = all(p is not None for p in triples[1])
            robust = all(p is not None for tri in triples for p in tri)
            if nominal:
                s, q, _ = triples[1]
                wd[f"midpoint_width_m_{q[1]-q[0]:.6g}"] += 1
                wd[f"center_minus_start_width_m_{(q[1]-q[0]+s[1]-s[0]):.6g}"] += 1
            if sign:
                hit("exact_budget_with_original_views", key)
            if sign and nominal:
                hit("exact_budget_and_brackets", key)
                if key not in grouped:
                    hit("exact_budget_and_brackets_not_detected_shared", key)
                for s in sign:
                    hit("earlier_and_nominal" if s < 0 else "later_and_nominal", key)
                if len(sign)==2:
                    hit("both_signs_and_nominal", key)
                if robust:
                    hit("exact_budget_and_brackets_all_shifts", key)
    return dict(scope="secondary along-path distance eligibility, no prediction scores",
                version=325529, archive_sha256=EXPECTED, readme_sha256=README,
                track_counts=counts, person_counts={k:len(v) for k,v in people.items()},
                track_counts_by_app=perapp, file_diagnostics=diagnoses, copy_screen=dup,
                window_counts=win, window_people={k:len(v) for k,v in support_people.items()},
                nominal_bracket_width_histograms=wd,
                verified_own_wheel_and_cross_clock_tracks=0,
                score_status="not_run_lineage_and_clock_provenance_unverified")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("readme",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    for path, h in ((a.data, EXPECTED),(a.readme, README)):
        with path.open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest() != h:
                raise ValueError("source digest differs")
    with zipfile.ZipFile(a.data) as z:
        result = audit(z)
    a.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
