# Round 07: map-constrained synthetic stress-test

The [fixed protocol](round07_preregistered.md) and model code were committed locally
before scoring; the publication preserves the same ordered file trees. This is synthetic
walking on one public street shape, not a field result. We simulate one 24-second excerpt
per draw. The map constrains the spatial path only; the model sees no map, coordinates,
direction or route identifier.

## Execution and audit

Three independent roots. All 256 training and 192 calibration draws per root were
retained. All 160 paired test draws per direction per root were retained (480 per
direction, 960 total independent simulated parent draws). Both geometries and auxiliary
worlds reuse the same draws. Each arm masks 10 records/10 occupied cells per view;
four legal negative and five positive offsets are analyzed separately. The endpoint
and position-only predictors were exactly invariant before aggregation. Mutating any
hidden observation leaves the corresponding model features exactly unchanged.

All 14 regression tests passed. The cloud CPU run took 4.84 s using Bash time;
the optional /usr/bin/time executable was absent. To reproduce from repository root:

```sh
python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pmsd.map_pilot \
  --map results/round06_kuramae_geometry.json --out results/round07_map_pilot.json
```

## Coverage and midpoint error

Informative proxy, fused ridge, 90% nominal intervals. Each row summarizes the
same independent draws for its three mask arms; coverage is in percent.
Widths are identical within each seed across arms, with mean full width 3.82 m
for the informative fused model. Fixed width can test conditional coverage at
equal declared uncertainty, not whether a model contracts its interval under a
synchronous gap.

| Geometry / direction | Sync coverage | Left coverage | Right coverage | Sync abs. error (m) | Left (m) | Right (m) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Straight / A2→A6 orientation | 85.83 | 87.97 | 88.67 | 1.014 | 0.921 | 0.910 |
| Mapped / A2→A6 | 84.58 | 86.15 | 85.67 | 1.043 | 0.982 | 1.008 |
| Straight / A6→A2 orientation | 87.92 | 91.72 | 90.46 | 0.913 | 0.837 | 0.877 |
| Mapped / A6→A2 | 87.50 | 86.41 | 84.96 | 1.003 | 0.970 | 1.044 |

On the mapped geometry, sync-minus-shift coverage changes are −1.56 and −1.08
percentage points forward, +1.09 and +2.54 reverse. All four seed-stratified
95% parent-bootstrap intervals include zero. In the reverse direction the
**paired change from straight to mapped geometry** in that same contrast is
+4.90 [+2.24,+7.86] pp and +5.08 [+1.92,+8.25] pp respectively, within the fixed
simulator. This is not evidence that the real site attenuates overconfidence;
it shows that a straight control is not automatically interchangeable with this
street shape for this simulator and predictor. Changing geometry changes both the
endpoint-chord projection and the position residuals, so the pilot cannot isolate
corners as the mechanism. Forward geometry interactions and all null-world
coverage contrasts include zero. Bounds are descriptive, not multiplicity-adjusted
or across routes.

[Machine-readable results](../results/round07_map_pilot.json) give all models and
worlds, per-seed means, widths, interval scores, denominators and bounds.
Unlike Round 02's learned neural synthetic experiment, this uses a noisy speed
proxy, shared dynamics across geometries, and a common-width predictor calibrated
on non-test procedural routes.

Geometry data: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright),
ODbL 1.0. See [Round 06](round06_reference_and_kuramae.md) for the operator
evidence, route scope and snapshot verification.
