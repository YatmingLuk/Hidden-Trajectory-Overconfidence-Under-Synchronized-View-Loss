# PMSD decision map and evidence boundaries

This is an implementation map back to the IdeaSpark design, not a revised
research claim. The inference target is the independently measured position
at the **time midpoint** of the mandatory outdoor street segment, projected
onto its oriented entry-to-exit chord. Street entry and exit are timed events;
they are not first/last phone fixes or points sampled from a public map.

## The question and the experiment

The intervention is only the **signed temporal shift of the full auxiliary
inertial mask**. Compare it to a synchronized mask while holding the position
mask, block length, both raw-row and occupied-cell deletion budgets,
endpoints, hidden target, trip, and fitted predictor fixed. Both inputs
remain masked at the target. Test earlier and later shifts separately with
equal eligible-offset weights within trip and then equal trip weights.
Recovery count describes the exchange, but is not the intervention.

The joint prediction is **lower synchronized coverage, higher median
absolute error, and interval width growing proportionally less than error**.
Coverage relative to nominal and paired coverage change are different
claims. Better point scores alone do not support undercoverage; missing or
imprecise evidence is not falsification. The S9 coverage threshold can
falsify independently of the width/error comparison. A second-city result
requires the rules and both neural models to remain frozen, not a refit.

| Part | Current evidence | What it can and cannot decide |
|---|---|---|
| S1: station operation and boundaries | Dated operating evidence and public walking geometry; some map links reconstructed with sensitivity checks | Eligibility and route design only. Neither a map nor its reconstruction labels a passenger midpoint or gives repeated event timings. |
| S2–S3: reference, clocks, support | ULISS/Tampere/other real-source audits; Vienna and ULISS fixed-model diagnostics; Nantes N1/N2 | These stress the data gates. Uncertainty in clocks, reference quality, and grouping is real. None is a qualifying street-transfer panel. Nantes is closed after failed phone clock admission. |
| S4–S5: masks and leakage | Exact mask accounting and mutation tests; synthetic geometry/pairing controls | Establishes the software behavior for tested cases. Does not demonstrate the hypothesis or replace the canonical real/benchmark input path. |
| S6–S7: learned, calibrated model contrasts | Source-disjoint synthetic Transformer and biGRU prototype; Gaussian oracle and real-data fixed bridge diagnostics | Evidence for the scoring chain and mechanisms, not a trained/calibrated pedestrian or transfer evaluation. The synthetic feature-exchange examples have mixed coverage signs. |
| S8: held-out city, real gaps, and reveal | Map-shape simulations; SHL/Dryad callback-availability observations | No frozen second-city passenger replication, no verified listener uptime plus street events, and no formal field reveal. A lack of callbacks does not prove logger uptime. |
| S9: inference and falsification | Formal decision rule in the design; no certified field denominator | Qualified dates and a fixed reporting family are necessary for a joint or falsification decision. Device logs, windows, offsets, and seeds cannot manufacture independent dates. |

## Gates for accepting more work

1. On the **ML experiment**, test the specified endpoint comparators and
   exact trip-side calibration plus the day-block decision path before
   increasing sample or model size. Retain nominal coverage, paired
   coverage/width/error, and the width/error cross-product; measure the
   ability to reject both positive and negative effects on known fixtures.
2. On **external validity**, use open data only. Admit a proposed main
   corpus only if evidence shows a qualifying dated line-direction/period,
   the actual timed boundaries, both original sensors, an independently
   timed position reference around the midpoint, and enough independent
   persons/dates for the prescribed split. A carefully chosen external
   benchmark may separately test the ML mechanism; it cannot fill the
   street-transfer cells. Do not expand convenience datasets just to add
   windows. Natural gaps require separate uptime evidence.
3. Test **differentiation from prior art** on the exact estimand, not merely
   on keywords. [Zaffran et al.](https://proceedings.mlr.press/v202/zaffran23a.html)
   already establish undercoverage conditional on missingness pattern;
   [Shah and Matam's GCS](https://doi.org/10.1016/j.seta.2026.105147)
   already uses synchronized gaps as an imputation-difficulty component;
   [CSDI](https://proceedings.neurips.cc/paper_files/paper/2021/hash/cfe8504bda37b575c70ee1a8276f3486-Abstract.html)
   is a probabilistic imputation comparator. The publisher material checked
   for GCS does not show the PMSD same-target matched-shift interval test;
   that is a bounded distinction, not proof of priority. Continue only
   with experiments or comparisons that distinguish PMSD from these
   established results, not with a general claim that synchronized gaps are new.

No result is promoted into the main claim simply because it is accessible,
larger, or has a more accurate reference. Keep synthetic, non-transfer
physical, and strict street-transfer evidence separate through reporting.
