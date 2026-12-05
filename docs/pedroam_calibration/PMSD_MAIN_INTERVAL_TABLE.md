# Main interval result: matched timing and frozen calibration

This manuscript table re-tabulated [F105](F105.md) with the two original hash-pinned F104 arm-summary files. No inference, new target reads, new windows, training, calibration updates, or held-out model replay. Verified the original English IdeaSpark and detailed card: fixed phone position mask, matched raw and occupied observation budgets, signed shift of the entire auxiliary mask, common target. This is the ordinary-walk interval bridge to the original hypothesis, not a scored street-transfer cohort.

## Table 1. Original centering rule

Entries are **synchronized / shifted** on identical support; smaller interval score is better. The raw and S1+P04 padded intervals have identical predictive medians. “Joint signs” counts comparisons where synchronous coverage is lower, midpoint error is higher, and the width increase is proportionally smaller than the error increase, evaluated per matched fit and magnitude; this is a descriptive count, not the formal population decision.

| Auxiliary gap shift | Interval | Coverage (%) | Width (m) | Midpoint MAE (m) | Interval score (m) | Paired joint signs |
|---|---|---:|---:|---:|---:|---:|
| Earlier | Raw | 80.95 / 81.95 | 6.718 / 6.803 | 2.538 / 2.512 | 13.605 / 13.585 | 12 / 336 |
| Earlier | Frozen padded | 99.30 / 99.30 | 21.868 / 21.953 | 2.538 / 2.512 | 22.082 / 22.166 | 0 / 336 |
| Later | Raw | 80.95 / 81.06 | 6.718 / 6.731 | 2.538 / 2.563 | 13.605 / 13.656 | 7 / 336 |
| Later | Frozen padded | 99.30 / 99.30 | 21.868 / 21.881 | 2.538 / 2.563 | 22.082 / 22.092 | 0 / 336 |

The raw synchronous coverage gaps are **−1.00 and −0.11 percentage points** for earlier and later shifts. Raw MAE differences have opposite signs: **+2.61 and −2.43 cm**. The frozen pad removes all 31 nonzero paired coverage gaps in the original centering branch, adds **15.15 m** to interval width in either arm and leaves the center unchanged. Although coverage rises, mean proper interval scores worsen by **8.44–8.58 m** across the four displayed arm-by-direction cells (exact range +8.436 to +8.582 m). Thus the equality of coverage coincides with substantially wider, worse-scoring intervals. The later-shift midpoint comparison is not interchangeable with the earlier one.

## Support and sensitivity

| Cohort | Walk/device panel | Eligible windows by absolute shift magnitude 1 / 2 / 3 / 4 s |
|---|---|---:|
| Hong Kong | P03 | 6 / 3 / 1 / 1 |
| Tampere | Pixel 7 | 6 / 6 / 6 / 4 |
| Tampere | Samsung A52 | 1 / 1 / 2 / 2 |
| Tampere | OnePlus Nord 2 | 7 / 5 / 5 / 4 |
| ULISS | TEST_04 | 6 / 6 / 6 / 4 |
| ULISS | TEST_05 | 7 / 3 / 3 / 2 |
| ULISS | TEST_06 | 4 / 3 / 3 / 5 |

Seven walk/device panels, not seven independent participants, and a window can contribute to more than one magnitude. Each sign and interval condition represents 336 descriptive fit/magnitude comparisons: seven panels × four magnitudes × two architectures × two recipes × three seeds. Each contributing panel × magnitude summary first averages its 1–7 eligible windows. The synchronized arm is reused across signs, and raw and padded versions share predictions and targets. No confidence intervals or independent-day inference. The separate alternative joint-centering sensitivity yields 10/336 and 7/336 joint-sign comparisons on raw intervals and zero for both after padding. Identical arm coverage under padding also holds for that sensitivity. The B-only centering isolation case is not treated as synchronized.

The [64-row machine-readable table](../../results/pedroam_calibration/PMSD_MAIN_INTERVAL_TABLE.csv) retains both ties, both signs, both calibration states, all synchronized and shifted metrics and their paired differences, plus the walk/device results and denominators. It is not necessary to count experimental configurations as extra recordings. [F148](F148.md) and [F124](F124.md) supply separate mechanism controls, and [F122](F122.md) is a negative control on quality-based width allocation. Their distinct targets, supports and intervention contrasts are not pooled with this table.

## Reproduce

Use the two existing F104 arm-summary artifacts, in the order phone then ULISS, from [F104's reproduction entry](F104.md). The script checks all three input hashes, all published F105 margins (by sign, by panel, and model/recipe), all pair and joint-sign counts, and exact raw/padded MAE identity before writing the finer panel-by-sign table. The additional stratification uses no window-level data.

```sh
python scripts/pedroam_calibration/manuscript_interval_table.py \
  results/pedroam_calibration/F105_joint_interval_ties.json \
  F104_PHONE_ARM_SUMMARIES.json F104_ULISS_ARM_SUMMARIES.json \
  /tmp/PMSD_MAIN_INTERVAL_TABLE.csv
```

CSV SHA-256: `dfe79c284c4eedfcfaebdac82f28fce886e1ecca40cf677d15148e3344390b6c`.
