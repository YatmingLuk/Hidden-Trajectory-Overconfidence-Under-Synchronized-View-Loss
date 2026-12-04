# F07: interval attribution on archived synthetic neural predictions

## Why this replay follows F06

The [fixed physical-observation baseline](pmsd_interval_attribution.md)
showed a coverage reversal explained by interval centers, not their widths.
That estimator uses a Gaussian bridge. This tests whether the explanation
carries to the two [already trained R02 synthetic predictors](../results/round02_synthetic/NOTES.md).
It reuses the saved test predictions after their original shared calibration.
No parameters, labels, calibration rules or partitions were changed.

Use the same center/half-width swaps as F06 (both half-widths are
transplanted together, so for asymmetric neural intervals the component
also includes asymmetry about the predicted median). Check full offset
support against the original summary first, then keep mirrored offsets of
equal magnitude in each trip, preserving both signs separately. Average
within offsets, trips and then training seeds. Each of three training
seeds used the same 120 test trips per constructed world, not independent
replications. The endpoint control is exactly invariant.

## Informative constructed world

Coverage columns are percentage points; all contrasts are synchronous
minus shifted. Positive error/width means a higher value for the
synchronized arm. Negative cross-product means the width ratio is below
the error ratio if their denominators are positive.

| Model / inertial shift | Coverage Δ | Center component | Half-width component | MAE Δ (m) | Width Δ (m) | Cross-product (m²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Transformer / earlier | +1.81 | −30.03 | +31.84 | +2.449 | +3.504 | −8.45 |
| Transformer / later | −1.39 | −23.16 | +21.77 | +1.738 | +2.492 | −5.98 |
| biGRU / earlier | +6.32 | −4.72 | +11.04 | +0.292 | +0.101 | −2.02 |
| biGRU / later | +1.88 | −10.63 | +12.50 | +0.063 | +0.013 | −0.47 |

In this fixture, half-width changes materially offset the drop associated
with the center for both models and directions. They do not merely
duplicate the center-only pattern of F06. The Transformer later comparison
has the three predicted **raw directions** on mean arms, but the seed-level
coverage contrasts are +1.67 / 0.00 / −5.83 points. Also, three null-world
comparisons have all three raw directions despite error changes below
2 mm; intervals with discretely estimated coverage can have nonzero
contrasts on finite samples even when the input view is noninformative.
These are not supported S9 decisions. The replay does not test a trained
model on real walking or on metro transfers, and does not motivate a new
primary threshold or a claim of calibrated conditional coverage. It shows
why a real test must report both signed contrasts, the joint metrics, and
the practical/inferential requirements, with attribution secondary.

## Why the two matched directions are not identical in the fixture

Equal |k| and equal deletion budgets do not guarantee equal informative
content. R02's synchronous B block covers cells 7–16, while its clean
synthetic acceleration is nonzero at 9–15. Enumerating the visible cells
in the [archived masks](../results/round02_synthetic/mask_examples.json)
against the acceleration formula in [R02](../pmsd/synthetic.py) gives:

| Absolute shift | Clean-signal cells newly visible, earlier / later | Sum of squared clean acceleration on those cells, earlier / later |
| --- | ---: | ---: |
| 1 | 0 / 0 | 0 / 0 |
| 2 | 1 / 0 | 1.414799 / 0 |
| 3 | 2 / 1 | 1.493900 / 1.414799 |
| 4 | 3 / 2 | 2.428596 / 1.493900 |

The sums are in (m/s²)² and exclude noise. The asymmetric +5 comparator
is not used in the mirrored table. This establishes one source of
directional asymmetry in the fixture, not a causal attribution of model
scores to those cells. It does not change the metrics, reweight the
directions, or motivate dropping one from the field test.

## Reproduction

Input artifacts are from Git base `bbbdcd906b74982ff3e1ee6b0aab07123155eddc`.
The script verifies every retained original row score, original full-support
aggregates and seed counts. It reproduces each mirrored score contrast
from the two components and emits seed-level averages and absolute
component magnitudes. No identifying observations are in its input or output.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_neural_attribution \
  --scores results/round02_synthetic/paired_scores.csv.gz \
  --summary results/round02_synthetic/summary.json \
  --out results/pmsd_neural_attribution.json
```

[Results JSON](../results/pmsd_neural_attribution.json) ·
[Reproduction script](../scripts/pmsd_neural_attribution.py) ·
[Findings ledger](FINDINGS.md)
