# Round 13: reference-quality stratification on two more Vienna dates

We preselected the first documented kinematic run on each of the two
cold-season dates with processed reference files: dataset 11 (December 16,
2025) and dataset 27 (January 15, 2026), one Pixel 7 Pro phone per rig.
The [TU Wien release](https://researchdata.tuwien.at/records/y6gxm-6mg51)
is CC BY 4.0, by Josef Dürnberger. The audit used six CRC-verified zip
members, 9,937,714 archive bytes. No sensor traces are redistributed.

- The tables are tab-delimited; Date/Time contains an internal space,
  and the headings differ from the November export. Parsed role
  labels are phase, code, and (only in dataset 11) Navigated. An initial
  fail-closed read stopped on the third role. We enumerated exact role
  strings and excluded all navigation-only brackets from both RTK gates,
  not silently merging them into RTK. Test fixtures reject unknown roles.
- Winter CET is UTC+1 in both selected dates. The publisher's separate
  per-run RINEX-derived UTC notes agree with the first valid GPS-provider
  phone fixes to the exported whole second for both runs. We used the
  phone elapsed time for the uncalibrated accelerometer anchored by these
  same-device GPS-provider fixes. Maximum absolute phone anchor residuals
  are 2.381 and 3.129 ms, respectively; these do not establish sub-second
  synchronization to the reference. Rovers and phones overlapped for
  279 and 326 seconds. Fused phone fixes were excluded.
- We report the exporter’s **phase-measured role** exactly. We did not
  infer an independently verified integer-fixed status, mount correction
  or actual midpoint-error bound from that name or the reported CQ 2D
  values. Medians were 0.013/0.020 m in phase mode and 1.022/1.121 m for
  code mode in datasets 11/27; those are **instrument quality indicators**,
  not measured accuracy. The export's navigation mode is less comparable.

| Dataset | Attempted 24 s windows | Matched, phase or code allowed | Matched, phase-only at endpoints and midpoint | Of those, both shift signs |
| --- | ---: | ---: | ---: | ---: |
| 11: December 16 | 10 | 6 | 2 | 2 |
| 27: January 15 | 12 | 12 | 3 | 2 |
| Total | 22 | 18 | 5 | 4 |

Using the additional reported CQ 2D ≤ 0.10 m gate at every required phase
bracket yields the same five windows. A +1-second reference label stress
test gives seven; a −1-second test still gives five. This is not a
clock correction. Changing the phone inertial timing to the logger UTC
column leaves the five phase-only windows, but reduces both-sign phase
support to three; arm support can change even when total windows do not.

**What this solves:** winter-time pairing, correct interpretation of the
export, and two independent collection dates with repeatable eligible
reference brackets. **What it does not solve:** five eligible windows from
two rig recordings are not a calibration cohort, do not identify
participant-disjoint groups, and do not validate a phone-to-reference
spatial transform or field uncertainty. A scalable next selection step is
to audit the publisher's small RTK tables first on explicit quality and
motion criteria, prior to opening more phone files or seeing model
performance. A highly filtered group describes high-reference-quality
epochs, not all walking conditions. No model was fit or scored here.

```sh
python -m unittest discover -s tests -v
python -m scripts.vienna_winter --raw ../raw/vienna/winter \
  --out results/round13_vienna_winter.json --download
```

[Machine-readable audit](../results/round13_vienna_winter.json).
