# Source-development neural comparison at common width

**Link in the evidence chain.** The [previous neural input ablation](ML_TIME_READOUT_SOURCE.md) holds each mask and inertial cell values fixed, providing relative time only to one reader. Its raw quantiles differ in both location and width. Here, for each existing forecast, keep its fitted median and apply the same symmetric interval full width to all three readers. This diagnoses the placement of the predictive center at a chosen coverage scale. The original IdeaSpark field experiment, F149/F150, and prior external test walks are unchanged.

**Reproduction and scope.** Deterministic replay of the original fit on the same three development folds, three seeds and same matched masks (Vienna 13/24/33, 5/14/9 physical windows), not a new fit recipe. The entire raw aggregate reproduced exactly before scoring. Each of the four branch summaries per seed within a rig uses the same physical windows, and each rig is weighted equally. No old formal holdout was reopened. Full widths 1, 2, 4.10, 8, and 20.40605848985106 m were fixed before this replay. The 4.10 m diagnostic uses the bridge width reported in [F116](F116.md) as a reference scale; the widest setting is near the previously used F150 point of comparison (20.403029 m), not exactly the same width. For full width w, median m and target y, the 90%-interval score is w + 20 max(|y − m| − w/2, 0). Equal-width score differences therefore track the mean amount by which targets fall outside these intervals. This is not calibrated coverage.

| Full width (m) | Position only: score / coverage | IMU values only: score / coverage | IMU plus relative time: score / coverage |
|---:|---:|---:|---:|
| 1 | 40.280 / 4.3% | 30.706 / 10.6% | 32.495 / 7.1% |
| 2 | 31.915 / 10.9% | 23.638 / 25.4% | 25.064 / 20.8% |
| **4.10** | **19.382 / 43.2%** | **14.353 / 60.4%** | **15.202 / 58.4%** |
| 8 | 8.805 / 86.2% | 9.398 / 91.7% | 9.453 / 91.5% |
| 20.40605849 | 20.406 / 100% | 20.406 / 100% | 20.406 / 100% |

Scores in metres (lower is better). Center MAE stays 2.455, 1.972 and 2.066 m, respectively, at every width.

**Findings.** At 4.10 m, adding inertial values alone beats position-only on each rig (score differences −9.148, −4.873 and −1.066 m). Overall it changes the interval-score advantage from **+2.933 m (raw)** to **−5.029 m (same width)**; for rig 33 specifically from +22.416 m to −1.066 m. Accordingly the raw-interval ranking does not describe the center ranking at this scale. At 8 m the position-only score wins despite covering fewer targets: the mean excess miss distance is smaller. At the widest band all scores tie at full coverage, with unchanged center errors.

Adding relative time still raises the score versus the same-value reader at 4.10 m on all three rigs (+1.327, +0.587 and +0.633 m) and in every pooled sign-by-mask branch. The mean gap narrows from +2.304 m (raw) to +0.849 m (same width). It stays positive at all four nonsaturated examined widths (+1.789, +1.425, +0.849 and +0.055 m). For this reader and these source folds, the time-tag disadvantage is still visible after widths are equalized. The next generalization question belongs to an independently acquired walk, not a winning width selected on these folds.

```sh
PYTHONPATH=. OPENBLAS_NUM_THREADS=1 python scripts/pedroam_calibration/pmsd_time_readout_equal_width.py VIENNA_R16 /tmp/pmsd_time_equal_width.json
```

[Script](../../scripts/pedroam_calibration/pmsd_time_readout_equal_width.py) SHA-256 `5e1cf802367980dd1715c39153b6912a7748ea63ccba6c686088b5bdc8b03352`. [Aggregates](../../results/pedroam_calibration/ML_TIME_READOUT_EQUAL_WIDTH.json) SHA-256 `1d26980c8e6666c83aa3cb535027a491dc04bb1544d32806bb3862a39ee89ac5`. No target points or per-window observations are published.
