# Round 07 fixed protocol: one held-out mapped street geometry

This plan is frozen before scoring. Neither the timestamps nor the people are real.
Use only the Kuramae A2–A6 OSM-derived polyline from Round 06 as held-out geometry.
No route identity, map coordinates, turn tags, or turn-related stop prior is exposed
to any model. For each test person and direction, pair the mapped route with a
straight route of the same arc length, simulated speed, start progress, sampling
and noise. Treat the two geometry arms and both sensor worlds as repeated views of
one draw, not extra independent samples. Do not tune on the test route, or claim
field replication, estimates of actual walking speed or transfer time.

- Unit: one 24 s subtrajectory, original direction independently generated per
  cohort, starting at uniform synthetic arc length at least 65 m before end.
  Simulated velocity is a clipped AR(1) process plus a possible independently
  located pause. Test draws are shared across geometry and worlds but generated
  anew across directions and seeds. No endpoint chord below 2 m in a matched test
  pair; if excluded, drop the paired geometry and preserve the denominator.
- Three random roots 701, 702, 703. Per seed: 256 procedural training draws and 192
  procedural calibration draws per sensor world, sharing the raw simulator seeds
  across worlds, but with disjoint draw sequences across partitions. 160 matched
  parent draws per test direction. Training/calibration use 300 m random polylines
  with independently drawn segment headings; never the held-out route. Endpoint
  coordinates are exact visible synthetic inputs. Other position fixes add
  isotropic Gaussian noise (1.5 m per axis). Informative B is speed plus independent
  Gaussian noise (0.22 m/s); null B is an independent trajectory's equally noisy
  speed generated from the same prior, not slotwise white noise. It is a deliberate
  speed proxy, not a validated phone IMU. No natural dropout simulated.
- Primary intervention: 1 s cells, 10-cell centered position mask fixed, auxiliary
  mask synchronous or every supported signed shift. Same target cell hidden by
  both views and exactly one raw observation per occupied input cell per view.
  Target: position at second 12 projected along the visible endpoint chord.
  Compute all arms with existing PMSD, no interpolation or normalization over
  hidden records. Average within shift sign before averaging parent draws.
- Predictors: endpoint midpoint, position-only ridge, fused ridge. Ridge runs on
  visible per-second position residual along the endpoint chord and auxiliary speed
  centered by chord/24; include validity flags. Use standardized features with
  ridge penalty 16 on summed squared error, unpenalized intercept; no search.
  Fit one arm per train draw, balanced between sync and the two signs, choosing
  supported offsets by frozen seed; choose one arm per calibration draw the same
  way. 90% split conformal intervals use one shared half-width within each
  seed/model/world, frozen before both geometries/directions (arm-conditional
  coverage is not guaranteed). Endpoint and position-only same-trip predictions
  and scores must be exactly invariant across arms. The width contrast is
  zero by construction and does not independently corroborate overconfidence.
- Primary descriptive outputs: absolute arm coverage, absolute error in metres,
  interval width and score; signed sync-minus-shift effects with all seed values
  plus 95% parent bootstrap percentile bounds stratified by seed. The bounds
  represent simulator stochastic variability within the fixed map/fit seeds,
  not uncertainty across routes, people or deployment. No hypothesis-test
  selection or posthoc exclusions. Retain failures and invariance checks.
