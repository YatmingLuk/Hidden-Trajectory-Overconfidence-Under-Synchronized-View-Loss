# Interval-center and interval-width attribution on fixed real windows

The [equal-magnitude replay](pmsd_dual_sign_real_scores.md) shows a
coverage reversal on ULISS depending on the sign of the auxiliary mask
shift. Coverage alone cannot tell whether the intervals moved or became
narrower. This descriptive replay separates those two reported quantities
without retraining, recalibrating, changing labels, or adding windows.

For each original nominal 90% interval, preserve its center and its
lower/upper half-widths as separate objects. On exactly the same hidden
target, score the two original intervals and both hybrids, assigning
centers and half-widths across the comparison arms. Average the marginal
change from replacing the center in the two possible swap orders, and do
the same for width. The sum equals the original score contrast for every
pair. Compute coverage and proper interval score, then average within
offsets and windows, then equally across the same person or rig groups.
Keep the two ULISS subsets and the Vienna subset separate. The direct
later-minus-earlier comparison uses the same absolute shift within each
pair. Also report unsigned component magnitudes to detect contributions
that cancel when averaged. No hybrid is a trained or recalibrated model.

## Results at the original reference label

Coverage changes are in percentage points. Parentheses give the part
attributed to replacing the interval width; the remainder is the
center part. No groups were added or merged.

| Cohort | Windows / magnitude pairs | Sync − earlier | Sync − later | Later − earlier |
| --- | ---: | ---: | ---: | ---: |
| Vienna R16 | 28 / 99 | +39.32 (0.00) | +12.73 (0.00) | +26.59 (0.00) |
| ULISS R17 | 12 / 30 | −9.72 (0.00) | +12.50 (0.00) | −22.22 (0.00) |
| ULISS R18 | 23 / 57 | −2.98 (0.00) | +13.23 (0.00) | −16.20 (+0.45) |

For all six nominal synchronized-versus-shifted comparisons, the mean
**absolute** pairwise coverage contribution of width was exactly zero,
not a cancellation of opposing effects. For direct later versus earlier,
the nominal exception was +0.45 points from width in R18, acting against
−16.65 points from the center. With the common reference clock labels
perturbed by ±1 s, center attribution still dominates: for the six
synchronized-versus-shifted comparisons at both stressed labels, the
largest absolute pairwise width contribution, averaged within window and
then in the original groups, is 2.08 points. Those labels are sensitivity
cases, not alternative clock estimates.

The proper score also rules out reading the reversal as a win or a loss
in interval quality without scoring. For example, R17 has **lower**
coverage for synchronized than earlier-shifted but better interval score
(−4.71 m), with center and width contributions of −4.80 and +0.09 m.
For R18 the direct later-minus-earlier coverage is also negative but the
proper-score contrast instead favors the later arm (−3.78 m).

**Interpretation.** The apparent coverage reversal in this fixed Gaussian
bridge arises from where it puts the interval, not a large change in how
wide it makes it. In this bridge the inertial input acts through step
variance, but that changes the relative weighting of retained position
observations, so the conditional center can move. This score attribution
does not establish the underlying physical cause of the trajectory error,
a calibrated neural effect, or a metro passenger result. For the main
experiment, coverage, point error and width must still be interpreted
jointly; the two shift directions should not be collapsed. If a learned
model shows the joint effect, the same add-up check can distinguish
interval misplacement from insufficient widening without changing the
primary endpoints.

## Reproduction

Use the same hash-checked raw paths as the equal-magnitude replay.
Base commit: `426109e8cb692695c53da32d4cf75066e37d1bb9`. The script
asserts the prior per-cohort denominators and original score contrasts.
Four additional tests cover pure center effects, pure width effects,
swapping arms and rejection of unmatched signed offsets. The full suite
passes (72 tests). Raw tracks and per-window predictions are not exported.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_interval_attribution \
    --uliss ../uliss --archive ../uliss.7z --readme ../uliss-readme.txt \
    --vienna ../vienna --out results/pmsd_interval_attribution.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -q
```

[Aggregate JSON](../results/pmsd_interval_attribution.json) ·
[Scoring script](../scripts/pmsd_interval_attribution.py)
