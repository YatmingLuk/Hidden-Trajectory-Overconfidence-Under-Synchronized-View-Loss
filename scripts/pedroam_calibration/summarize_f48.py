import csv,json,statistics as st
from collections import defaultdict
from pathlib import Path

r=list(csv.DictReader(open("F48_grouped_holdout_scores.csv")))
assert len(r)==240
m=defaultdict(list)
for row in r:
    m[row["panel"],row["recipe"]].append(row)
print("# PMSD F48 | Holdout replay of three frozen calibration scales\n")
print("""**Private aggregate backup.** Re-read IdeaSpark S5–S7 and findings F11, F27, F31–F36, with private F37 and F47. This round tests whether the change after adding the independent P01 walk carries through to the same held-out scores. The three pads were frozen before scoring. No threshold selection, model changes, windows, reference targets, frame choices, or mask changes were made. P02 and P03 were not used.

All 12 model states match the archived digests. All 240 fit/panel/sign/arm rows replicate both F37 calibrations to 1e-8 or better for coverage, width, median MAE and interval score. The new pad was then applied to those same predictions. Physical unit: ULISS S2 is 26 windows across three walks by one reserved participant; Tampere S3/S4 are two walks, with 33/13 shared windows and two phones per walk. The repeated scores below average six fits and paired sign/arm groups within each recipe. Devices, seeds and windows are not independent people. The stable observed endpoint frames are unchanged.

All scores are in metres except coverage. Changes compare the three-block result to the earlier two-block result unless indicated. Lower interval score is better.

| Panel | Recipe | Coverage (S1 / two-block / three-block) | Mean width change vs two-block | Mean interval-score change vs two-block | Mean interval-score change vs S1 |
|---|---|---:|---:|---:|---:|""")
def mean(g,k): return st.mean(float(x[k]) for x in g)
for (panel, recipe), g in m.items():
    cov=[100*mean(g,p+"_coverage_fraction") for p in ("s1","s1_p04","three_block")]
    wc=mean(g,"delta_vs_s1_p04_width_m")
    sc=mean(g,"delta_vs_s1_p04_interval_score_m")
    s0=mean(g,"delta_vs_s1_interval_score_m")
    print(f"| {panel} | {recipe} | {' / '.join(f'{x:.2f}%' for x in cov)} | {wc:+.3f} | {sc:+.3f} | {s0:+.3f} |")
print()
changed=[x for x in r if int(x["windows_with_any_crossing_vs_s1"])]
print(f"The new scale changes coverage on **{len(changed)}/240 grouped score rows** relative to S1 (groups share predictions and are not independent). The exact original pad in 10 fits yields numerically identical results in every panel/sign/arm in those fits. The two changed fits have the following per-panel coverage changes, averaged across signs and arms; counts below are groups, not independent windows.")
print()
print("| Seed | Model | Recipe | Panel | Changed coverage arms / 4 | Mean coverage Δ vs S1 (pp) |")
print("|---:|---|---|---|---:|---:|")
keys=defaultdict(list)
for x in r:
    if abs(float(x["delta_vs_s1_width_m"]))>1e-12:
        keys[x["seed"],x["architecture"],x["recipe"],x["panel"]].append(x)
for (seed,arch,recipe,panel),g in keys.items():
    n=sum(int(x["windows_with_any_crossing_vs_s1"])>0 for x in g)
    print(f"| {seed} | {arch} | {recipe} | {panel} | {n}/4 | {100*mean(g,'delta_vs_s1_coverage_fraction'):+.3f} |")
print("""
The predictive median and its MAE are unchanged for every pad. The companion table retains signed paired S7 contrasts rather than aggregating away the two shift sides. This is an ordinary walking holdout comparison: it isolates the effect of changing the empirical calibration tail, while keeping the data and the relative-gap scoring fixed. Retain the three scales as separately named comparisons, not test-selected alternatives. P02 clock provenance or a distinct new independent time-aligned dataset can support another calibration extension; the present heldout stays fixed. No raw trace, per-window predictions or model weights are attached. No public release was made.

To rerun, use the pinned public project revision e85668041b931d6de3490edcd2bc5f4bec13f5f0, published Vienna/Tampere member manifests, and the verified ULISS v2 release. Extract S2 with `extract_s2.py`. From the repository root, run `PYTHONPATH=. python pmsd_f48_fixed_holdouts.py <data>` with PyTorch 2.8.0+cpu, the grouped F37 anchors and the SHA-256 pinned F47 scalars. Run this summary script in the grouped CSV directory. The scores only load the declared test inputs and Vienna fitting inputs; they do not access the PedROAM archives.
""")
