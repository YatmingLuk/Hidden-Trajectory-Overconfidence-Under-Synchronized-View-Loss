# PMSD findings ledger

**Read this as an argument, not a run log.** A finding belongs here if it
changes an interpretation, closes a plausible alternative explanation, or
changes what experiment can answer the question next. Full English notes,
outputs and reproduction commands remain linked. Repeated confirmations
and candidate rejections can update the nearest existing finding instead
of creating a new one.

**Question.** With the same trip, frozen predictor, street endpoints,
hidden temporal midpoint, location mask and per-view deletion budgets, does
synchronizing the two gaps instead of shifting only the inertial gap reduce
coverage, increase point error, and produce proportionally too little interval
widening? See the [IdeaSpark alignment map](pmsd_research_alignment.md).
Label every finding as design/fixture, synthetic, real non-transfer, or
strict field. Evidence does not automatically transfer between those levels.

## The model-evidence chain

| ID · Evidence | Question → Finding | Decision it changed → Next question |
| --- | --- | --- |
| **F01 · Design and synthetic neural** | [R01 paired design](../README.md#round-01-core-protocol) isolates temporal overlap at equal deletion budgets. [R02](../results/round02_synthetic/NOTES.md) shows that a learned model can lose point accuracy without consistently losing coverage. | Keep coverage, error and width separate. Is this divergence possible even with correct posterior centers, or is it just a weak learned model? **→ F02** |
| **F02 · Analytic synthetic** | [R09 oracle](round09_gaussian_oracle.md): exact posterior intervals retain 90% coverage under each mask, while the same centers and a pooled width can under-cover one arm. Changing which precise observations are visible can also reverse the error ordering. | Equal observation counts do not imply equal information, and pooled calibration does not certify mask-specific coverage. Can an operating-width recalibration actually help, rather than just trade coverage among arms? **→ F03** |
| **F03 · Synthetic intervention and controls** | [R10 width reallocation](round10_width_budget.md) can raise synchronous-arm coverage at fixed mean width while hurting proper score and the worst shifted arm; [R11 reflection](round11_mirror_control.md) separates physical direction from sampling differences. [D1](pmsd_decision_kernel_results.md) independently verifies why unequal sign support requires equal trip-side calibration weights. | Do not promote sign-only width allocation to a remedy. Preserve signed comparisons, a proper score, and the exact calibration weights. Can these comparisons be made and interpreted on physical signals without pretending they are transfer trips? **→ F04** |
| **F04 · Real non-transfer feasibility and scoring** | [ULISS](uliss_v2_audit.md) and [Vienna](round15_vienna_prospective.md) show admissible paired masks can be constructed on real signals. The fixed-model [Vienna R16](round16_vienna_real_scores.md), [ULISS R17](round17_uliss_external.md) and [ULISS R18](round18_uliss_moving_results.md) scores disagree across directions, sources and some clock stresses; more windows do not supply more people. | Treat direction and reference timing as possible explanations, not nuisance to average away. Does the reversal remain when signs see the same windows and the same shift magnitudes? **→ F05** |
| **F05 · Real non-transfer matched reanalysis** | [Dual-sign and equal-magnitude replay](pmsd_dual_sign_real_scores.md): all 63 cohort-windows remain; ULISS still reverses the sign of the coverage contrast. Nominal lower coverage does not coincide with higher point error in the replayed cohorts. | Different window membership and absolute shift size do not explain the ULISS reversal in this fixed baseline. Is the interval misplaced, too narrow, or both? **→ F06** |
| **F06 · Real non-transfer attribution** | [Center/width swaps](pmsd_interval_attribution.md): across the six nominal sync-versus-shift comparisons, changing the center reproduces the coverage differences, while swapping only widths never changes inclusion. | Do not label this Gaussian baseline's coverage reversal as a widening failure. Does the same explanation apply to the archived, independently trained neural predictors, using the same attribution and no new fit? **→ F07** |
| **F07 · Synthetic neural reanalysis** | [Frozen neural replay](pmsd_neural_attribution.md): unlike F06, half-width changes matter in the informative neural baseline and often offset the drop associated with the center. Transformer later-shift has −1.39 points coverage, +1.74 m error, and a negative width/error cross-product on the mean arms, but seed coverage contrasts are +1.67 / 0 / −5.83 points; signs alone can also appear with sub-2-mm error changes in the null world. | F06 is not a model-independent mechanism. Retain paired practical thresholds and inference as primary, and attribution as an explanation, not an extra admission gate. Does the trained feature contract survive on independently referenceable physical data? **→ F08** |
| **F08 · Real non-transfer input compatibility** | [Input audit](pmsd_real_input_contract.md): the real logs do not expose R02’s signed longitudinal channel as a ready, verified measurement. Vienna has timestamped orientation, but timing is not yet frame or mask-isolation validation. The alternative position-residual + inertial-activity representation passes 435 input checks on all 63 archived windows. | Do not call a same-shape feature swap external neural replication. Next learned test needs independent source training/calibration on the compatible representation, or a validated mask-safe signed reconstruction. The compatible path is tested in **F09**. |
| **F09 · Learned pilot on real non-transfer signals** | [R16→ULISS replay](pmsd_real_neural_pilot.md) trained a small new model on Vienna; disjoint ULISS S1 and S2 were used for adjustment and test. The raw full earlier comparison has coverage −3.85 pp and MAE +0.028 m, not the later comparison; S1 padding increases sync width to 19.11 m and saturates coverage at 100% in all arms. | This does not establish undercoverage or its absence after calibration. Same-weight pad-path analysis can explain how the descriptive contrast disappears without selecting an adjustment on the test labels. **→ F10** |
| **F10 · Frozen physical pilot sensitivity** | [Exact pad path](pmsd_neural_pad_path.md): the full model reaches all-arm saturation by +3.721 m per side, well before the +8.373 m S1 pad. Coverage contrasts can reverse below that plateau; the A-only contrast is zero throughout. | A 100% coverage tie at this padding level cannot discriminate between the mask arms. Do not tune with the S2 boundary. Broader independent calibration and test groups, or a qualifying transfer packet for the field branch, can change the scientific status; another pad fit on these people cannot. **→ F11** |
| **F11 · External physical input support** | [Tampere shared acquisition](pmsd_tampere_shared_support.md): two simultaneous device streams on each of two walks admit 130 common mirrored windows, 46 with fixed rover midpoint brackets. Using the same physical point, the residual still differs across the two phones’ chord frames. | A separate frozen physical test is feasible; use both devices on common windows, but compare within-device contrasts and do not treat the replicates as independent or attribute differences to hardware alone. **→ F12** |
| **F12 · Frozen neural replay on a second physical test source** | [Matched Tampere walk results](pmsd_tampere_frozen_neural.md): the raw full model has the hypothesized directions in all four S3 device-by-sign cells, in none on S4. On S3 the old S1 pad yields 100% sync coverage on Pixel and 78.79% on OnePlus, despite similar mean widths; mask-only S3 has zero raw coverage gap. | The F10 ceiling is not universal and the raw effect varies by walk and acquisition. Separate device-derived chord/target coordinates from inertial contents before interpreting device differences as physical mechanisms. No S9 or metro result. **→ F13** |
| **F13 · Fixed-position inertial substitution** | [Crossed Tampere inputs](pmsd_tampere_crossed_inputs.md): at identical B availability the S3 gap follows position-side acquisition, not the donor of inertial values, although some metrics change when B values move. | Split the contribution of observed chord coordinates from the interior measurements by holding both sensor streams fixed and crossing only the observed endpoint frame. **→ F14** |
| **F14 · Observed endpoint-frame sensitivity** | [Fixed-sensor frame swap](pmsd_tampere_chord_frame.md): for S3 Pixel the raw earlier coverage contrast flips from −13.13 to +1.77 pp under the other observed chord; a common chord does not erase the two phones’ discrepancy. | Distinguish endpoint-frame sensitivity from B values and from other differences in positioning. Predefine endpoint handling rather than pick the better-looking chord. These physical diagnostics do not fill the actual-transfer evidence gap. |

## The field-evidence chain

The model chain addresses what the diagnostic measures. This separate
chain establishes where a result could support the actual transfer
claim; improvements in the model chain cannot compensate for missing
same-trip measurements.

| ID · Evidence | Question → Finding | Decision it changed → Next question |
| --- | --- | --- |
| **D01 · Route and mapped sensitivity** | [Dated operating examples](metro_evidence.md) support the mandatory-street premise; [map-shape pilot](round07_map_pilot.md), [second shape](round08_hongo_replication.md) and [Shanghai repair sensitivity](shanghai_repair_results.md) show geometry alone can change the simulated coverage contrast. | Map shape is useful for scenario design, not a measured trajectory. Do the already recorded walks verify street boundaries and a usable capture clock? **→ D02** |
| **D02 · Exact-walk provenance** | [Shanghai and Guangzhou captures](pmsd_two_capture_event_recovery.md) confirm stages, and [Shanghai geometry corroboration](pmsd_shanghai_preview_geometry_crosscheck.md) confirms the corridor but does not identify a unique meter-scale path. Shanghai preview time is not verified capture time; the Guangzhou release cuts across transitions. Neither establishes paired native sensors and independent timed position for that same walk. | Keep media as route evidence. Do not splice trips, infer unseen motion, or convert playback span to a measured period distribution. What evidence would actually admit a first pilot? **→ D03** |
| **D03 · Scientific admission** | [Admission review](pmsd_scientific_admission_review.md) separates a single scored trip from later multi-day, cross-city, repeated timing and natural-gap claims. No strict transfer from the audited archives qualifies for the first pilot yet. | **Open:** a reusable same-trip packet with street endpoint times/positions, native position and inertial inputs, independent time-aligned midpoint truth, and an eligible same-budget pair. A qualifying single trip can be scored before the replication panel exists. More route confirmations alone cannot unlock this step. |

### How to extend the ledger

Before a new run, name the exact predecessor above and the competing
interpretation or decision it could resolve. Afterward, record the
observed result (including nulls or contradictions), evidence level,
link to the English report and work products, and what the result actually
changes. If it changes nothing, record it in the technical notes or update
an existing entry instead of promoting it here. If it cannot affect the
research question, design, interpretation, or a live evidence gap, do not
run it just to add a round. Branches may be independent when they serve
different prerequisites; do not invent a causal progression between them.
