# Round 11: physical reversal control for the synthetic street experiments

This [prespecified follow-up](round11_mirror_protocol.md) uses the same
street shapes and frozen parent-seed structure, but a deliberately different
clock representation and re-fit model. It does not retroactively fix Round
07/08 or establish a direction effect in real passengers.

## Identical physical evidence and masks

Both inputs now have the symmetric integer-time support 2–22. The forward
synchronous block is 7–16; the reverse block is its reflection, 8–17.
Forward legal offsets are −4…−1 and +1…+5; the reverse legal set is
−5…−1 and +1…+4. All legal pairs have matching deleted records/cells,
and the target time remains hidden in both. We reflect the physical
position noise, position residual sign, centered speed and its noise,
and both complete masks. All 160 test parents per seed/site and all
256 training and 192 calibration parents per seed were usable; site,
support, mask and direction reuse the parents. The 480 shared test
parents are not additional people or independent sites. The reflected
predictor's directional interaction is numerically zero within
7.04e−16 in reported metrics on paired support, as required by construction.
The endpoint-only mask contrast is exactly zero. A hidden-value mutation
test and independent forward/reverse mask enumeration pass.

## Where the excerpt was sampled matters

With a fixed synthetic speed and no noisy observations or model, the
90th percentile absolute true midpoint deviation at Hongo was **2.59 m
forward vs 3.99 m reverse** under the old separate coverage of the physical
street. It is **2.58 m both ways** on exactly paired excerpts. Kuramae's
corresponding values are 1.91/2.04 m for the old rule and 1.99/1.99 m for paired
excerpts. This isolates a geometry/domain-selection difference before
introducing missing data.

For the ordinary informative fused ridge at Hongo, the descriptive
forward-minus-reverse **absolute coverage** gaps across sync/left/right
are 6.25/7.86/6.50 pp under old supports, vs 0.00/1.15/0.08 pp with paired
physical windows. This was measured with the same revised timestamps,
model and mask-reflection rules in both support regimes. It does not
mean the synchronized-gap *effect* was inherently directional:

| Map | Forward-minus-reverse sync-minus-shift, old support (left/right) | Same, paired support (left/right) |
| --- | ---: | ---: |
| Kuramae | −0.47 / +0.67 pp | +0.21 / +1.17 pp |
| Hongo | −1.61 / −0.25 pp | −1.15 / −0.08 pp |

All informative mapped direction × mask intervals span zero, as do the
paired-minus-old interaction intervals. Reported signs identify the
physical mask corresponding to the forward signed offset, not the same
numeric sign in reverse. The paired result argues for avoiding the
old independent support when interpreting directional calibration.
It also leaves any general synchronization effect and real-world
coverage open: mirror invariance is a control, not a remedy for
conditional undercoverage.

## Reproduction

22 regression tests passed; the single-thread run took 22.38 s. Initial
run failed at a route endpoint by floating-point roundoff
(`ValueError: out of route`). A separately tested tolerance of 1e−12 m
clips only boundary rounding; genuine overruns are still rejected.
No outcomes were scored before this implementation correction.

```sh
python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pmsd.mirror_control \
  --kuramae results/round06_kuramae_geometry.json \
  --hongo results/round08_hongo_geometry.json --out results/round11_mirror_control.json
```

[All arms and paired estimates](../results/round11_mirror_control.json).
Street geometry: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright),
ODbL 1.0.
