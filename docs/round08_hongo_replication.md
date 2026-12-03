# Round 08: unchanged simulator on a second street geometry

The [geometry gate](round08_route_gate.md) fixed the Shanghai exclusion and
Tokyo Hongo-sanchome fallback before looking at model scores. Shanghai is not
a negative experimental result: the map has neither entrance joined to the
pedestrian network. This round is a second street shape in Tokyo, not a
replication across countries or field samples.

We ran the unmodified Round 07 simulator and ridge implementation. It reused
the same seed roots and within-direction simulated parent draws, so the two
rounds do not double the independent synthetic sample count. The calibrations
matched bit-for-bit, and all straight-course means matched Round 07 within
1.5e−14 in their reported units. All 160 parents per direction and per seed
were retained. The endpoint/position-only and hidden-value controls still pass.
All 15 regression tests passed; the single-threaded run took 4.74 s using Bash
time. There were no real passenger traces, speeds or durations.

Informative auxiliary proxy, fused ridge, nominal 90% interval. Mean width was
3.82 m and held fixed across arms. CI = descriptive 95% parent bootstrap,
stratified by seed, without multiplicity correction.

| Direction on mapped link | Coverage sync / left / right (%) | Sync minus left (pp), CI | Sync minus right (pp), CI | Abs. error sync / left / right (m) |
| --- | ---: | ---: | ---: | ---: |
| M21 exit 2 → E08 entrance 3 | 80.83 / 81.82 / 85.46 | −0.99 [−3.91, +2.03] | −4.63 [−7.83, −1.04] | 1.105 / 1.109 / 1.000 |
| E08 entrance 3 → M21 exit 2 | 76.04 / 75.26 / 78.21 | +0.78 [−2.61, +4.06] | −2.17 [−5.71, +1.54] | 1.264 / 1.354 / 1.330 |

One signed contrast undercovers in this simulator for this shape; the other
three intervals include zero, as do all mapped null-proxy contrasts. In the
reverse direction the **map-minus-straight change in sync-minus-left coverage**
was +4.58 pp [+0.94,+8.44], close to Kuramae's +4.90 pp. The corresponding
right interaction was +0.38 pp [−3.33,+4.29], unlike Kuramae's +5.08 pp.
The models do not see map shape; the simultaneous changes in observation
geometry and endpoint projection are not isolated. Two hand-selected map
shapes and a shared simulator do not support city, traveler or algorithm-level
generalization. Note the larger coverage drop versus nominal for **all** Hongo
reverse arms: generic geometry transfer can break marginal calibration
independently of the masking contrast.

```sh
python -m unittest discover -s tests -v
python -m scripts.round08_routes --raw ../raw \
  --summary results/round08_route_gate.json --map results/round08_hongo_geometry.json --download
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pmsd.map_pilot \
  --map results/round08_hongo_geometry.json --out results/round08_hongo_pilot.json
```

Live extracts may differ; take the committed fixture for byte-stable scoring.
[Full scores](../results/round08_hongo_pilot.json).
