"""Recompute the campus-versus-earlier comparisons as separate walk/device panels."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import mean

BASE = Path(__file__).resolve().parents[2] / "results/pedroam_calibration"
PADS = ("s1", "s1_p04", "three_block")
METRICS = ("coverage_fraction", "width_m", "interval_score_m", "predictive_median_mae_m")

def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))

def aggregate(sources):
    out = {}
    for prefix, rr, ncol in sources:
        bins = defaultdict(list)
        for r in rr:
            if r["arm"] in ("sync", "shifted"):
                bins[r["panel"], r["recipe"]].append(r)
        for (panel, recipe), data in bins.items():
            assert len(data) == 24 and len({tuple(r[k] for k in ("seed","architecture","sign","arm"))
                                            for r in data}) == 24
            assert len({r[ncol] for r in data}) == 1
            for r in data:
                assert len({r[f"{p}_predictive_median_mae_m"] for p in PADS}) == 1
            result = {
                "windows": int(data[0][ncol]), "cells": len(data),
                **{p:{m:mean(float(r[f"{p}_{m}"]) for r in data) for m in METRICS} for p in PADS},
            }
            for p in PADS[1:]:
                result[p+"_minus_s1"] = {m:result[p][m]-result["s1"][m] for m in METRICS}
            out.setdefault(f"{prefix}:{panel}",{})[recipe] = result
    return out

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("grouped", type=Path)
    a = p.parse_args()
    sources = [
        ("F51", rows(BASE/"F51_grouped.csv"), "paired_windows"),
        ("F52", rows(a.grouped), "paired_windows"),
        ("F48", [r for r in rows(BASE/"F48_grouped_holdout_scores.csv") if
                 r["panel"].startswith("S3_") and r["panel"].endswith("/oneplus")], "test_windows"),
    ]
    print(json.dumps(aggregate(sources), indent=2, allow_nan=False))

if __name__ == "__main__":
    main()
