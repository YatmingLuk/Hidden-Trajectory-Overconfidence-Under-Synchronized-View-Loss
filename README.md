# Hidden Trajectory Overconfidence Under Synchronized View Loss
Research prototype for the Paired Mask-Shift Diagnostic (PMSD). **This repository does not yet contain any validated result from metro transfers.**

**[Findings ledger](docs/FINDINGS.md):** what each key result changed, how it motivates the next experiment, and what remains open.

**[Independent calibration and fixed holdout replay (F37–F49)](docs/pedroam_calibration/README.md):** trace how acquisition choice changes calibration and the coverage–width trade-off on measured ordinary walks.

## Experimental scope
- Test whether a synchronized, continuous gap changes interval coverage, width, and point error versus a whole auxiliary-mask shift with identical per-view raw-record and occupied-cell budgets.
- Keep both visible endpoint records and the hidden scoring time fixed; require both views to be masked at the scoring cell. Enumerate all supported signed shifts and weight trips equally within sign. A constrained uniform sparse joint draw is a secondary reference.
- Controlled synthetic fixtures and true pedestrian logs are separate. Mandatory outdoor metro transfer scenarios require a same-name line pair, exit gates, public street, and re-entry; actual transfer evidence is not implied by generic walking recordings.
- Commit only source, configuration and non-identifying derived outputs. Raw third-party observations and credentials stay outside the checkout.

## Round 01: core protocol
```sh
python3 -m unittest discover -s tests -v
```
The tests exercise integer grid anchoring, matched counts, exact sparse count and rank, hidden-value mutation, reference uncertainty with a *shared* target, equal trip weights, and split-disjoint participants, dates, and traversals.

## Next gates
1. Check the [ULISS open deposit](https://doi.org/10.57745/ZCBIIB) for track/clock/reference and paired-mask feasibility. It contains two people, not enough to form disjoint training, calibration and holdout by person; no inflated sample size from windows.
2. Run the synthetic CPU training/score chain on independently generated mechanism and null worlds.
3. Audit a second independent dataset; do not claim frozen replication without a qualified source and target. Separately pin dated operating and street-geometry evidence for the strict metro cases.

## Round 02: synthetic CPU fitting
See [results and limitations](results/round02_synthetic/NOTES.md),
the committed synthetic per-trip/per-offset scores, and [seed case evidence](docs/metro_evidence.md).
The point-error response does not establish overconfidence: coverage changes were inconsistent.
Install CPU PyTorch 2.7.1 from the official CPU wheel index, plus NumPy. The cloud environment did
not use a desktop, lab server, paid API, or data collection.

## Round 03: measured feasibility on licensed public walking data
The [ULISS audit](docs/uliss_v2_audit.md) measured grid support and parsed timing on six real
tracks without treating windows as independent or claiming a transfer measurement.
The 24 s/1 s configuration has 56/62 windows with a valid shift, 49/62 with both signs,
and 56 verified exact sparse draws. At 2 s, sparse support is empty under the fixed joint rule.
See [counts](results/round03_uliss.json) and the extraction/audit commands in the note.

A [bounded Mobile-GVIO probe](docs/mobile_gvio_range_audit.md) retrieved the pinned
Outdoor-1 reference member without downloading or expanding the ROS bag. This is a candidate
for a subsequent independent data audit, not a replication result.

## Round 04: second public-source ingest
The [clock and mask support audit](docs/round04_clock_and_support.md) covers one licensed
Tampere phone walk with an independently carried rover solution, and a bounded Mobile-GVIO
ROS prefix. The Tampere logged UTC and event-clock assignments can produce equal denominators
while changing which windows enter the paired experiment. No real-data model result is claimed.

## Round 05: full pedestrian cohort and clock stress
The [Tampere traversal census](docs/round05_traversal_census.md) covers all 15 dynamic logs:
14 aligned streams across six physical walks on two days. The unchanged equal-budget rule
admitted 643 of 823 device-windows (591 both signs). A logged-UTC substitution changed
membership on 13 streams; the sample does not support a date-disjoint three-way split.
See [aggregate per-stream results and source checks](results/round05_tampere_cohort.json).

## Round 06: reference preflight and first real street geometry
The [Nantes and Kuramae audits](docs/round06_reference_and_kuramae.md) separate
a real walking reference that lacks verified synchronization from an independently sourced
map of one mandatory-street interchange link. Neither is a measured passenger result.

## Round 07: held-out map simulator pilot
[Matched mapped and straight trajectory experiments](docs/round07_map_pilot.md)
show that the coverage contrast under synchronized synthetic gaps does not
consistently carry over to the mapped trajectory. No field effect is inferred.

## Round 08: second street-geometry stress test
The [route gate](docs/round08_route_gate.md) records why West Nanjing Road
was not simulated. The [Hongo-sanchome fallback](docs/round08_hongo_replication.md)
uses the prior frozen simulator and a second public map shape, not field data.

## Shanghai reconstruction sensitivity
The [supplemental corridor experiment](docs/shanghai_repair_results.md)
keeps the original network-exclusion audit intact. Nine explicit assumptions
probe sensitivity to missing links; one informative contrast changes by
3.70 percentage points. These are not measured pedestrian routes or field results.

## Round 09: analytic information versus calibration control
The [Gaussian oracle](docs/round09_gaussian_oracle.md) separates genuine
information loss from pooled interval undercoverage. Equal observation counts
do not ensure the same amount of information or even order the masks.

## Round 10: practical recalibration at equal interval width
[Width-budget results](docs/round10_width_budget.md) distinguish a higher
synchronous-arm coverage from a genuine improvement: sign-only reallocation
improved that arm but worsened minimum offset coverage and interval score
on both held-out street shapes in the informative synthetic settings.

## Round 11: strict physical direction and mask reflection
The [direction control](docs/round11_mirror_control.md) shows how independently
sampled excerpts can create directional coverage gaps before any
direction-by-mask effect is established. The two directions now see exactly
the same records with mirrored timestamps and masks.

## Round 12: external TU Wien source qualification
The [one-run independent RTK audit](docs/round12_vienna_source.md)
finds that time convention and reference solution quality are separate gates:
8/8 device-windows have matched supported masks, but only 1/8 has fixed
RTK at all target/endpoint brackets under the primary clock interpretation.
The note also indexes the completed evidence and remaining real-data gaps.

## Round 13: winter reference quality across two dates
[TU Wien winter source checks](docs/round13_vienna_winter.md) distinguish
phase, code and navigation-only records. Eighteen matched device-windows
become five when a phase solution is required at every reference bracket.
This is a quality-gated real-source feasibility result, not a calibration set.

## Round 14: reference-first source triage
A [frozen reference-quality filter and a one-phone follow-up](docs/round14_vienna_reference_screen.md)
found 14 candidate rig recordings on three dates without opening the full
archive. The single selected phone confirmed 9 phase-quality matched
device-windows (8 stable under the reference label stress), not 21:
reference-only availability is not a paired-data denominator.

## Round 15: prospective three-date support check
[Top-reference candidates on two additional dates](docs/round15_vienna_prospective.md)
replicate paired mask feasibility under the phase-quality gate. The primary
three-date set contains 31/48 qualified device-windows; 30 are stable to
the reference label stress. This does not certify person-disjoint calibration.
