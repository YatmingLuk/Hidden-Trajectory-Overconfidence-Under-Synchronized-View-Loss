# Round 18 frozen protocol: secondary moving-start alignment on ULISS

Only runs 02–05, all and only the frozen R17 failures due to moving in
the presumed static intervals. Do not reuse scored run 06 or the distinct
no-motion holdout from run 01. Keep the R17 evidence intact and report this
as a secondary analysis motivated by the measured failure mode.

Use the same local North/East mapping, metre and m/s² candidate scales,
WGS84 GPS-to-ENU, GPS TOW and reference bracketing as R17. Let zero be
the first common timestamp. Fit only a constant two-component translation
(median paired handheld minus foot positions) on [0,20) seconds; no
rotation, rescaling, clock offset, trajectory matching, or fitting to
score windows. Fit needs ≥10 bracket-qualified original GPS samples.
Test the unchanged translation on both independent early segments
[20,40) and [40,64), each with ≥12 pairs. On each segment require median
raw accel norm 8–12 m/s² (also in fit segment), median residual
separation ≤10 m, norm of median residual vector ≤5 m, p90 foot and
handset displacement from the first-five median ≥5 m, and signed
displacement cosine ≥0.5 over the paired vectors with RMS mismatch
≤max(5 m,0.5 × foot RMS). Keep these coarse sanity checks fixed across
all four runs. Never treat them as measurement error bounds or use them
to correct the target at scoring time.

Score only the same post-holdout grid and eligibility rules as R17.
Additionally require epoch minus 1.5 s ≥ first common +64 s, so neither
endpoint selection nor the earliest possible stressed reference bracket
can touch alignment/holdout epochs; capture removals by stage. Use unchanged
R16 estimator and paired budget/offset/invariance tests, same stress
radii and label shifts, and per-person then equal-person aggregation.
Only publish counts and aggregate diagnostics. The foot reference remains
a distinct body location and not a phone accuracy certificate. This
secondary analysis cannot establish actual passenger effects or calibration.
