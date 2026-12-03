# Round 15: prospective cross-date check of reference-first triage

For the two dates not used for the initial [Round 14 phone follow-up](round14_vienna_reference_screen.md),
we audited exactly the top frozen reference candidate for each date:
dataset 13 for December 16, 2025 and dataset 24 for December 18, 2025.
Dataset 33 for January 15, 2026 is the earlier untouched one-run result.
No model predictions were used in selection. Source: [TU Wien](https://researchdata.tuwien.at/records/y6gxm-6mg51),
CC BY 4.0. The two new smartphone checks read six named, CRC-verified
archive members using 13,506,830 archive bytes; no full archive was downloaded.

For both new records, the first non-fused GPS-provider fix agrees exactly
with the published RINEX-derived UTC indicator, and the Leica reference
overlaps 300 and 579 seconds under the declared winter CET convention.
The phone GPS/elapsed anchor residual maxima are 3.837 ms and 5.430 ms;
neither certifies subsecond cross-device synchronization. The same
24-second PMSD grid, counted observation budgets, phase-measured RTK
and reported CQ2D ≤ 0.10 m at all required reference brackets were used.
A separate gate fixes the same candidate window IDs across both ±1-second
reference-label perturbations, not the minimum of their marginal counts.

| Date / rig run | Windows on common support | Phase-quality matched masks | Both offset signs at nominal settings | Strict matches surviving both time perturbations |
| --- | ---: | ---: | ---: | ---: |
| Dec 16 / 13 | 11 | 6 | 5 | 6 |
| Dec 18 / 24 | 22 | 16 | 14 | 16 |
| Jan 15 / 33 (Round 14) | 15 | 9 | 9 | 8 |
| Total | 48 | 31 | 28 | 30 |

For the two new runs, five and fourteen windows respectively support both
signs under all three reference labels. Also replacing the phone event clock
with logger UTC leaves five and thirteen, respectively. We do not infer that
months/dates identify different operators. These are documented kinematic
survey-rig sessions, not proof of pedestrian mode or actual transfer trips.
The earlier unselected kinematic runs are feasibility evidence only and are
not added to these prespecified cross-date denominators. We evaluated
no trajectories or predictive intervals in this round.

## Next narrow scoring check, separate from field calibration

1. **Freeze the three runs, target epoch, eligible masks and reference gates.**
   Use preplanned fixed, no-fit estimators. Begin with endpoint-only and an
   A-only positional smoother, then test a two-view variant whose per-cell
   motion cue uses only retained device-axis acceleration. If absolute heading
   is unverified, use orientation-independent activity magnitude only as a cue
   to process uncertainty, not as calibrated acceleration or an odometer.
   Do not transfer a trained synthetic speed-proxy model directly onto IMU.
2. **Keep sensors and reference distinct.** Visible endpoints must be
   GPS-provider phone observations in a fixed tolerance outside the masked
   cells, declared before viewing scores. Establish one local ENU frame
   using documented ECEF/geodetic conversions, audit export consistency and
   do not align clocks or coordinates to optimize results. Compute the
   external RTK midpoint target projected on the same visible chord for
   both arms, with reference used for quality/scoring only. If an endpoint
   or frame cannot be verified, report exactly which input gate drops it.
3. **Score conservatively.** On the same accepted windows report nominal
   MAE, width, proper interval score and coverage differences by rig and
   date, with both signs and endpoint invariance. Show analyses at common
   target shifts or several shared target-uncertainty radii using
   adversarial bounds over the *same* target in both arms. They are
   sensitivity scenarios, not validated field error bounds. Vendor quality
   indicators and whole-second time checks do not bound physical truth
   error. Do not use windows as independent people, tune on these three
   scores or declare calibrated transfer performance. If inadequate for a
   task-level confidence claim, report that explicitly.

```sh
python -m unittest discover -s tests -v
python -m scripts.vienna_prospective --raw ../raw/vienna/prospective \
  --screen results/round14_reference_screen.json \
  --prior results/round14_reference_followup.json \
  --out results/round15_vienna_prospective.json --download
```

[Full range provenance, quality exclusions and stable intersections](../results/round15_vienna_prospective.json).
Twenty-nine tests passed. No OpenAI API or paid service was used.
