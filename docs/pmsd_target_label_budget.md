# F20: how many labelled target draws help under hidden coupling shift?

Follow [F19](pmsd_source_shift_calibration_pilot.md) using identical
input distributions and frozen masks, but two distinct target
coupling regimens. Fit 4,000 source-only draws once and freeze their
per-mask radii from 2,500 independent source draws. In 80 independent
repetitions, draw separate target adaptation and test populations.
Each repetition uses fresh test observations (4,000 per regime), and
pairs test observations across regimes and methods. Use nested adaptation
sets of 8, 16, 32, 64, 128, 256 or 512 **labelled synthetic draws**.
One draw supplies its one target for all three masked inputs, not three
independent labels.

Compare equal target label budgets: **radius only** keeps source
centers and uses all target labels to recalibrate each arm; **center +
radius** uses the first half for a ridge update toward the source center
coefficients (penalty 1 in the normal equations) and the disjoint second
half for each radius. Use the split residual rank ceil(0.9(n+1)) and
report unavailable when it exceeds n; do not fill it with the widest
observed finite radius. No test point is used in these updates.
The world-aware oracle uses the exact conditional Gaussian center
and nominal radius; lower proper interval score is better.

| Target labels / method | Median worst-arm coverage range, two target regimes | Mean proper score as multiple of the oracle | Repetitions meeting both descriptive checks |
| --- | ---: | ---: | ---: |
| 0, frozen source | 73.3–73.9% | 1.214–1.306 | 0% both |
| 64, target radius only | 89.4–89.7% | 1.155–1.242 | 0% both |
| 128, target center + radius | 88.8–89.6% | 1.145–1.146 | 5–10% |
| 256, target center + radius | 88.3–89.0% | 1.068–1.071 | 52.5% both |
| 512, target center + radius | 89.7% | 1.033 in both (rounded) | 78.75–81.25% |
| World-aware oracle | 89.7–89.8% | 1.000 | 98.75% both |

Descriptive checks: every arm has empirical coverage ≥88%, and the
mean interval score across arms is ≤1.10 times the matched oracle.
These are an illustrative operating point, not a paper threshold or a
universal adequacy rule. At 512, retaining the original centers and
recalibrating radii still gives 1.140–1.223 times oracle interval score,
and zero of 80 repetitions per target meet both checks. The median
worst-arm coverage masks considerable replicate variability; the 512
center+radius 10th percentiles are 86.8–87.0%.

**Decision.** Small target samples can restore average interval
coverage by widening the interval, not by correcting the wrong center.
In this construction larger labelled samples for both operations
approach better scores, but even 512 do not consistently meet the joint
operating point. This is a dose–response in two designed shifts,
conditional on one pretrained source fit and known benchmark regimes,
not a minimum required number of field trips. Vary source training
seeds and compare stronger learned centers on the same labelled budgets
before quoting a model-level reliability claim.

```sh
node scripts/pmsd_target_label_budget.mjs > results/pmsd_target_label_budget.json
```

Independent Node execution reproduced all 330 numeric fields within
(10^{-12}) (maximum difference below (9\times10^{-16})).
Python unittest discovery reported 80 passing existing tests.

[Full results](../results/pmsd_target_label_budget.json) ·
[Reproduction script](../scripts/pmsd_target_label_budget.mjs).
