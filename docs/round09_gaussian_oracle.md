# Round 09: equal deletion budgets do not determine information or coverage

The [prespecified construction](round09_oracle_protocol.md) is a geometry-free
counterexample, not an estimate for actual passengers or sensors. Each arm
uses the same true target and equal deletion budgets. The interval methods
have identical exact posterior point estimates; only interval width allocation
changes. Weights for the pooled interval are fixed at one third per group,
not retrofitted to the most favorable shift.

For bridge covariance S, retained observation matrix H and noise covariance R,
the conditional variance is
v = cᵀSc − cᵀSHᵀ(HSHᵀ+R)⁻¹HSc, where c selects the first 12 increments.
In the null case the auxiliary covariance block is kept while its
cross-covariance with the target and position observations is zeroed.
Posterior residuals are normal with mean 0 and SD sqrt(v), so widths
can be compared at exact group coverage without a model-fitting error.
The analytic population-mean interval score and MAE are also retained.

## Primary result

Informative B. Group entries respectively show **sync / left / right**; left
and right are means over supported shifts.

| Increment correlation | B noise | Expected abs. error (m) | Coverage using pooled 90% width (%) | Width using per-mask oracle 90% interval (m) |
| ---: | --- | ---: | ---: | ---: |
| −0.4 | Uniform | .480 / .474 / .470 | 89.59 / 90.06 / 90.34 | 1.980 / 1.953 / 1.936 |
| 0 | Uniform | .639 / .615 / .607 | 88.98 / 90.32 / 90.70 | 2.635 / 2.534 / 2.504 |
| +0.7 | Uniform | .865 / .788 / .771 | 87.65 / 90.83 / 91.52 | 3.565 / 3.250 / 3.181 |
| −0.4 | Adversarial precision | .447 / .467 / .460 | 90.77 / 89.35 / 89.88 | 1.845 / 1.924 / 1.895 |
| 0 | Adversarial precision | .594 / .628 / .614 | 90.99 / 89.10 / 89.91 | 2.449 / 2.590 / 2.530 |
| +0.7 | Adversarial precision | .720 / .827 / .792 | 92.54 / 87.96 / 89.51 | 2.970 / 3.409 / 3.266 |

Under uniform reliability, the synchronized gap worsens posterior point
accuracy for the group averages, even though per-mask oracle intervals cover
**exactly 90% in every mask**. At correlation +0.7, pooled-width evaluation would
show pooled coverage 87.65% for sync despite overall coverage 90.00%;
the right-offset group has 91.52%. Giving each mask its appropriate
variance restores conditional coverage without improving its point estimate.
In the deliberately heterogeneous world, exchanging observations can replace
high-quality, retained observations with low-quality ones, and the ordering
reverses in all three prespecified correlations. Equal deletion counts control
an observation budget, not equal diagnostic information. In both reliability
profiles the independent auxiliary null produces exactly zero arm-level
differences up to numerical tolerance despite preserving its temporal covariance.

These results explain why poorer errors do not alone establish overconfidence
and why pooled 90% calibration is insufficient to certify coverage on a
specific observation pattern. They do not show that the facts of the real
street transfer generate either reliability profile, that neural models learn
this conditional variance, or that prior map simulations reflect any particular
field mechanism.

## Reproduction

Seventeen regression tests passed. Alternate precision-update variance matched
within 1.67e−15 m². Across all per-arm checks of 200,000 draws per condition,
the largest Monte Carlo disagreement was 0.095 pp for coverage and 0.166%
relative for MAE. The one-thread cloud run took 5.31 s. All denominators and
scores are in [the result JSON](../results/round09_gaussian_oracle.json).

```sh
python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pmsd.gaussian_oracle \
  --out results/round09_gaussian_oracle.json
```
