# F35: two independent PedROAM acquisition blocks support the paired calibration design

**Alignment.** F33 found a single-pass calibration tail. F34 identified
native event loss after resampling as an archive-level bottleneck. The
English IdeaSpark S5/S6 requires raw-count and occupied-cell matched
paired windows, with independent midpoint positions and grouping before
fitting. This technical screen changes no existing roles: Vienna is fit,
ULISS S1 (including TEST_03) is calibration, and ULISS S2 and Tampere
remain held-out. No model or pad was scored here.

## Primary source and selected records

The [PolyU PedROAM release](https://github.com/IPNL-POLYU/PedROAM-Dataset)
publicly offers session archives with native phone logging and separately
measured board-center trajectories. Before reading scores, select one
person from each of two distinct day sessions: P02 on 22 April 2026 PM,
and P04 on 23 April 2026 PM. Do not use the P02 recording also present on
the second day. This is a calibration-only candidate: other cohorts and
devices are unaffected. The author states that project code/data licenses
are pending; this is a read-only feasibility audit. Permission for use
in a publishable calibration result is unresolved.

Each selected participant has native Android GPS-only, non-mock Fix rows,
raw hardware-GNSS timing, and separate SensorLogger uncalibrated
accelerometer records from the same handset. The GNSSLogger text has
accelerometer header descriptions but no inertial observations, so use
the actual SensorLogger file. The reference measures a back-mounted board
via another acquisition system, rather than deriving positions from the
handset position or accelerometer. The physical target is the board
center; there is no calibrated fixed phone-to-board lever arm.

| Acquisition | Native GPS fixes / native accelerometer records | Published reference rows accepted | Exact paired / attempted windows | Both directions | Same magnitudes in both directions |
| --- | ---: | ---: | ---: | ---: | ---: |
| Apr 22 PM, P02 | 3,921 / 390,815 | 3,847 | 150 / 158 | 98 | 88 |
| Apr 23 PM, P04 | 1,558 / 154,178 | 1,535 | 49 / 62 | 21 | 12 |

The GPS-week/seconds labels and UTC conversion agree for every reference
epoch in these exports using the fixed 18 s offset. The p95 absolute
raw handset hardware/app UTC clock discrepancies are 15 ms (P02) and
6 ms (P04). Motion timestamps are monotone and internally consistent
with that logger's elapsed clock; this is not an independent
measurement of cross-app hardware latency. The largest supplied
nearest-reference time differences for accepted rows are below
0.096 s. GPS-fix/board coordinate separation has medians 10.99 m and
9.75 m in the unadjusted frame; this measures separation, including
handset GPS error and body offset, not reference accuracy.

Use only reference rows explicitly marked valid (true/1), native
events, the frozen 24 s / 1 s grid and 10-cell mask, original phone
endpoints, the 1.25 s midpoint bracketing bound, and exact positive
B exchanges preserving raw and occupied-cell counts. The 199 paired
windows are two acquisition blocks, not 199 independent people. The
100 mirrored windows are the directly comparable support style for
the earlier native model pilots. This is ordinary outdoor
pedestrian evidence, with separate field-transfer conclusions.

## Freeze roles before any calibration scores

Keep the original S1 numeric pads and all test results as the baseline.
After reuse rights and the published cross-app timestamp/reference
conventions are sufficiently established, compare a separate extended
calibration panel with the same six frozen fits per recipe. Reserve one
equal share of calibration mass each for original ULISS S1, P02 Apr 22,
and P04 Apr 23, then keep the existing symmetric-window, sign and offset
weights within each block. Keep S1 TEST_03 and its original internal
weight, rather than allowing the 100 new windows to swamp nine old
windows by count. Report unmodified baseline and extension separately,
and describe this as cross-acquisition calibration rather than a new
test city. Freeze this prospective weighting without looking at any
extension or test scores.

Two [WHU–Baidu walking release packages](https://github.com/curlyVero/WHU-Baidu-Dataset/releases/tag/v1.0.0)
were also hash-checked and opened: their seven handset/watch logs show
native Fix and UncalAccel records, but the released walk packages have
no separate reference trajectory member. RuDaCoP's [author paper](https://arxiv.org/abs/1908.03609)
describes independent dual-foot reference and inertial phone streams;
the published phone-core table did not establish a native location
view, and the temporary download's public byte request did not
complete. Neither replaces the PedROAM technical candidate.

```sh
# Original date folders from the author's download links; no raw files redistributed.
python -m scripts.pmsd_pedroam_calibration_support ped-0422.zip P02
python -m scripts.pmsd_pedroam_calibration_support ped-0423.zip P04
```

[Provenance and aggregate technical screen](../results/pmsd_pedroam_calibration_support.json) ·
[WHU package inventory](../results/pmsd_whu_walk_inventory.json).
