# Results spine: Hidden Trajectory Overconfidence Under Synchronized View Loss

Working manuscript outline, 5 December 2026. Observed results, the next test, and the field evidence gap have different roles. The [approved ML plan](ML_PILOT_PLAN.md) and original [IdeaSpark decision map](../pmsd_research_alignment.md) remain unchanged.

## 1. Start with the original question and the comparison that identifies it

On a mandatory outdoor transfer between lines at a same-name station, does synchronizing the missing blocks in phone location and inertial observations lower predictive interval coverage, increase error at the hidden temporal midpoint, and increase interval width by proportionally less than the error increase? Compare the synchronized gap with a signed temporal shift of the complete inertial gap on the same trip. Keep the predictor, street endpoints, location mask, target time, and per-view budgets (raw records and occupied cells) fixed. Score against independent time-aligned position projected onto the oriented street-endpoint chord. The two shift directions and coverage relative to nominal are distinct reporting quantities.

**Design and supporting evidence.** Synthetic controls in the [findings ledger](../FINDINGS.md) show that point error and coverage can diverge and that a pooled interval can lose coverage by mask even when its centers come from the correct posterior. Real non-transfer walks support mask feasibility and show direction- and recording-dependent coverage patterns. They motivate reporting coverage, signed and absolute center error, interval width, and a proper score together. These are mechanism and feasibility results.

## 2. Lead with the measured ML result: forecast skill and observation value separate

Pilot A takes a common coarser input and restores the observations for each rich arm separately. Each rich arm nests within its own coarse-to-rich comparison; the synchronized and shifted rich arms are not nested in each other. The event is that the independently referenced chord-projected position at the hidden temporal midpoint is at or behind the constant-speed midpoint. Keep two questions separate: (i) does a frozen forecast beat simple probabilities? (ii) does restoring observations improve that forecast on the same windows? Lower Brier score is better; rich minus coarse below zero favors restoration.

| Real non-transfer evidence | Frozen model versus baselines | Same-window restoration |
|---|---|---|
| [F134](F134.md), one instrumented Vienna forest walk, 9 windows (7 lower- and 2 higher-speed contexts) | Coarse Brier 0.20864 / 0.21576 (earlier / later shift); rich 0.20716–0.21559. Both beat source prevalence 0.25232 and endpoint-speed baseline 0.23991. | Four pooled, within-walk Brier changes range from −0.00237 to −0.00017. Some higher-context comparisons worsen. |
| [F135](F135.md), one naturally handheld Hong Kong walk, 12 windows (11 / 1) | Coarse Brier 0.30452 / 0.30347; rich 0.30308–0.30534. Both rank behind source prevalence 0.24515 and ahead of endpoint speed 0.32853. Rankings survive the registered clock perturbations. | Changes range from −0.00040 to +0.00158. One contrast improves; three worsen. The largest contextual probability revision is under 0.24 percentage points. |

**Result sentence.** Across these two acquisitions, the learned model's ranking against source prevalence reversed before restoration, while restoration changed Brier scores by at most 0.00237 in magnitude. A gain after adding observations and good probability forecasts on a new walk are separate measured outcomes. Windows are repeated observations within each walk. These acquisitions span different settings and collection configurations; the contrast describes the observed reversal rather than isolating its cause.

**Secondary result, Pilot B.** On one previously scored handset walk ([F122](F122.md), 83 matched windows), holding the center and average full width (3.442 m) constant, quality-based width allocation covered 17/83 versus 25/83 for constant width, with a higher (worse) mean interval score (105.78 vs. 101.11). Center MAE was unchanged at 6.358 m. This is an equal-budget test of the current width rule, kept separate from Pilot A and from the original field hypothesis. The unrestricted-width comparison answers a different question. Reproducible aggregates for both pilots: [F145](F145_EVIDENCE_SYNTHESIS.md).

## 3. State the next discriminating ML result before seeing it

Use one genuinely new complete naturally handheld walk with both predeclared endpoint-speed contexts represented and an independently timed same-take reference. Keep the readout, two baseline definitions, feature rules, context threshold, and signed masking frozen. On common windows, report Brier and log loss of coarse and each rich forecast against frozen prevalence and endpoint-speed probabilities; separately report paired rich-minus-coarse scores and signed probability revisions by context. The planned five eligible windows per context give descriptive support for this Pilot A protocol; a single walk remains one independent acquisition.

- Improvement from restoration with a remaining prevalence deficit locates a usable observation increment without recovering baseline-relative transfer skill.
- A coarse win with little restoration change puts the forecast advantage before the intervention.
- Gains on both axes, or on neither, are separate recorded outcomes. With one acquisition, each conclusion is specific to that walk.

## 4. Return to the original field claim with a one-pair entry point

Existing Shanghai, Kuramae, and Guangzhou material documents route evidence at different levels; even verified street boundaries and walk duration are different measurements from a same-take location stream, inertial stream, and independent timed position near the query. **Field status: zero verified scored street-transfer pairs in the audited sources.** The field column is open, not a negative outcome. See [scientific admission review](../pmsd_scientific_admission_review.md).

The next field result needs one dated qualifying street transfer, its actual exit/street/re-entry evidence and timed street endpoints, joinable native position and inertial streams, and an independent midpoint point or defensible bounded position reference from that same trip. Verify provenance and clock alignment without looking at model scores. Apply the frozen eligibility rules and score one supported equal-budget pair even if only one direction is supported. Keep the midpoint hidden from predictors in both arms. Report the two predictions, absolute center errors, widths, proper scores and whether each interval contains the target, or the ranges of these outcomes over an independently justified reference set. Those are outcomes for that pair; coverage rates and the original joint population test belong to replicated trips under the predeclared design. Neither a second city nor the Pilot A context floor is a condition for this descriptive first case.

**Narrative order:** exact intervention → distinct observed ML outcomes → frozen test on a new acquisition → first field demonstration → replication and original joint hypothesis test. The results above cover the first two steps; the remaining steps are prospective.
