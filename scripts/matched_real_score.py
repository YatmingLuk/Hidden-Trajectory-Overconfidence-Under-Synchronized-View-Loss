"""Re-score only dual-sign windows from the archived R16--R18 cohorts.

Inputs: the same manifests/raw files as R16--R18; no windows added.
Only group counts and aggregate scores are exported.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pmsd.day_inference import values
from scripts.uliss_external_score import ARCHIVE, README, cohorts, prepare
from scripts.uliss_moving_score import CASES, moving_align
from scripts.vienna_score import EXPECTED, METRICS, one_rig, setup

SIGNS = ("left", "right")
ARMS = ("sync", "offset")


def matched(data, mirror_mode=None):
    rows = []
    before = one_rig(data, collect=rows, mirror_mode=mirror_mode)["counts"]
    out = {}
    for shift in (0, "stable_0", -1, 1):
        label = 0 if shift == "stable_0" else shift
        suffix = f"label_shift_{label:+d}s"
        # Zero is the nominal dual-sign panel. Other labels reuse its time-stable subset.
        keys = [f"{arm}/{sign}/{suffix}" for sign in SIGNS for arm in ARMS]
        stable_keys = [f"sync/{sign}/label_shift_+1s" for sign in SIGNS]
        selected = [r for r in rows if all(k in r for k in keys)
                    and (not shift or all(k in r for k in stable_keys))]
        if shift == 0 and len(selected) != before.get("both_signs", 0):
            raise ValueError("paired window count differs from archived definition")
        if not selected:
            continue
        for row in selected:
            a = row[keys[0]]
            b = row[keys[2]]
            if not np.array_equal(a, b):
                raise ValueError("synchronous arm differs by shift direction")
        out[shift] = [np.asarray([r[k] for k in keys]) for r in selected]
    return before, out


def combine(cohorts_by_group):
    answer = {}
    for shift in (0, "stable_0", -1, 1):
        groups = {k: np.stack([r for panel in panels for r in panel.get(shift, [])])
                  for k, panels in cohorts_by_group.items()
                  if any(shift in p for p in panels)}
        if not groups:
            continue
        if set(groups) != set(cohorts_by_group):
            raise ValueError("clock stress drops a group")
        m = np.mean([x.mean(axis=0) for x in groups.values()], axis=0)
        s, e, _, l = m
        d = [s-o for o in (e,l)]
        # Same convention as the project's S9: negative means the width
        # ratio is below the error ratio when both denominators are positive.
        cross = [float(values([*s[:3], *o[:3]], .9)[-1]) for o in (e,l)]
        answer[shift] = dict(windows_by_group={k:len(v) for k,v in groups.items()},
             sync=s.tolist(), earlier=e.tolist(), later=l.tolist(),
             sync_minus_earlier=d[0].tolist(), sync_minus_later=d[1].tolist(),
             sign_interaction_earlier_minus_later=(d[0]-d[1]).tolist(),
             width_error_cross_product_earlier_later_m2=cross)
    return answer


def main():
    p = argparse.ArgumentParser()
    for arg in ("uliss", "archive", "readme", "vienna", "out"):
        p.add_argument("--"+arg, required=True, type=Path)
    p.add_argument("--mirror-mode", choices=["support", "exact"])
    a = p.parse_args()
    for path, sha in ((a.archive, ARCHIVE), (a.readme, README)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError("ULISS input differs from frozen SHA-256")
    fresh = json.loads((a.vienna / "r16_manifest.json").read_text())
    frozen = json.loads(Path("results/round16_vienna_score.json").read_text())["extraction"]
    if fresh["member_checks"] != frozen["member_checks"]:
        raise ValueError("R16 extracted members differ from frozen manifest")
    results = {}
    for stage in ("vienna_r16", "uliss_r17", "uliss_r18"):
        panels = {}
        support = {}
        ids = EXPECTED if stage == "vienna_r16" else ((6,) if stage == "uliss_r17" else CASES)
        for n in ids:
            if stage == "vienna_r16":
                group = key = str(n)
                data = setup(a.vienna, n)
            else:
                group, key = cohorts(n)
                kw = dict(align=moving_align, guard_early=True) if stage == "uliss_r18" else {}
                _, data = prepare(a.uliss, n, **kw)
            if data is None or data[-1]["gate" if stage != "vienna_r16" else "pass"] != (
                    True if stage == "vienna_r16" else "pass"):
                raise ValueError(f"archived admission failed: {stage}/{key}")
            support[key], panel = matched(data, a.mirror_mode)
            panels.setdefault(group, []).append(panel)
        expected = dict(vienna_r16=28, uliss_r17=12, uliss_r18=23)[stage]
        if a.mirror_mode is None and sum(len(p[0]) for group in panels.values() for p in group) != expected:
            raise ValueError(f"archived dual-sign denominator differs: {stage}")
        results[stage] = dict(archived_support=support, matched=combine(panels))
    output = dict(metric_order=METRICS, cohorts=results)
    if a.mirror_mode is not None:
        output["mirror_mode"] = a.mirror_mode
    a.out.write_text(json.dumps(output,
                                indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

