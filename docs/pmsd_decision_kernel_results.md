# D1 results: calibration weights and falsification boundaries

The frozen [D1 fixture](pmsd_decision_kernel_protocol.md) found a real
implementation difference in the evaluation chain. Giving each trip equal
total weight (as in the earlier complete-sign synthetic prototype) produced
an interval adjustment of **0**, while the IdeaSpark equal-trip-side rule
produced **10** on the same 90% calibration fixture. These are **synthetic
nonconformity units**, not passenger errors or a re-estimate of prior
experiments. In the original complete-sign fixture the two schemes give
equal numbers of side contributions per trip, so this result does not
invalidate prior values. A real one-sign/two-sign mixture must use the
trip-side rule. Adding equally scored offsets to one side did not change
that side's weight.

The added endpoint comparator tests check source-only standardization,
omission of a constant feature, stable distance ties, and one interpolation
residual per calibration trip. The S9 fixtures confirm that coverage-only
falsification is available with valid bounds, equality is inconclusive,
and joint support is impossible without the required error/floor/cross-
product bounds. These are decision functions on supplied bounds, **not**
confidence intervals, field claims, or evidence for the hypothesis.
The existing synthetic fitting code is left untouched; integration,
the grouped bootstrap, and the source/target gates remain explicit.

```sh
python -m pmsd.decision_kernel
python -m unittest discover -s tests
```
