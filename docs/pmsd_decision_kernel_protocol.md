# D1: verify the exact S6 calibration and S9 decision primitives

This is a software and estimand audit before any larger model run. It does
not change N1/N2, select a dataset, or test the field hypothesis. The earlier
synthetic implementation has two sign pools on the constructed complete
fixture and calibrated with equal trip weights. The frozen IdeaSpark rule
gives equal weight to eligible **trip-side pairs** even when some trips lack
one sign. Audit this distinction with a fully specified mixed-sign fixture.

* Run the card's 90% pooled calibration on ten trips. Nine trips each have
  one supported sign and zero nonconformity in both arms. One trip has both
  signs and nonconformity 10 in both arms. Compare the exact inverse weighted
  CDF under equal trip-side mass and the prior equal-trip scheme. Verify the
  same result if a side consists of several equally scored legal offsets.
* Verify endpoint comparators using only chord length and time for
  source-training-standardized nearest neighbors; omit constant columns,
  resolve ties by stable trip ID, and do not fit neighbors on evaluation.
  Use the calibration-only interpolation residual quantiles, one per trip.
  Confirm deterministic invariance if the same endpoints are scored twice.
* Verify strict inequalities at the S9 support/falsification boundary:
  a valid coverage-only bound can falsify, equality is unresolved, and
  joint support requires adverse coverage and error, valid positive floors
  on offset width/error, and negative cross-product upper bound. Day-block
  interval generation, family registration, and field pilot remain
  separately required. No confidence claim from fixture-provided bounds.
