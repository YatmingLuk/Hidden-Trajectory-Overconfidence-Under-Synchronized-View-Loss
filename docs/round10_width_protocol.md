# Round 10 fixed-width-budget calibration protocol

Before seeing new scores, fix the estimator and the comparison. The task is
to test a practical analogue of the Round 09 oracle while holding prediction
centers and average reported width constant. It is not a field experiment.

Reuse the exact Round 07/08 training and calibration generator, split sizes,
seed roots, ridge point fit, masks and both worlds. Use only pooled residuals
and preassigned signed arms from the calibration partition for interval
calibration. Each calibration parent contributes one residual (not an entire
set of correlated mask evaluations): assigned sync/negative/positive groups
in the original balanced order, offsets uniformly within sign by frozen seed.
Compare, separately by fit root and sensor world:

1. **Pooled**: one split-conformal 90% half-width, identical to the prior run.
2. **By sign**: same quantile separately for sync, negative, positive.
3. **Matched-width by sign**: multiply the three sign-specific radii by pooled
   radius divided by the equal-weight mean of those three radii. This uses
   no test inputs or target geography, and gives exact per-root mean-width
   parity for the same 1/3 weighting of sync/negative/positive as the scoring
   rule. It does not carry a split-conformal guarantee after normalization.

Use all supported offsets, same cohorts per tested geometry as previously,
Kuramae and Hongo, both directions, and an arc-length-matched straight
control for each. Existing Round 07/08 synthetic parents are reused,
not new additional independent people; Shanghai variants are out of scope
for this question. Test all arms and worlds; no choose-best shipping claim.
Assert pooled scores reproduce the prior JSON and the point estimates/
absolute errors are invariant across calibrators. Baseline training,
test exposure and target never change; the only intervention this round
is the half-width. Endpoint and position-only mask controls remain checked.

Primary: equal-sign average coverage and proper interval score; minimum
coverage over individual offsets, and worst shortfall below 90%. Secondary:
coverage per sign, mean absolute deviation of signed coverage from 90%,
and gain/loss by sign. Report interval width, MAE and all denominators.
Parent-stratified paired bootstrap (2,000, seed 10002) uses the same
resample for both methods and does not pool directions, shapes or seeds
into extra observations. Report CIs on matched-minus-pooled aggregate
coverage and interval score; no multiple-testing correction or universal
coverage guarantee. The lower nominal coverage due to unseen shape is a
separate question from allocation among mask arms.
