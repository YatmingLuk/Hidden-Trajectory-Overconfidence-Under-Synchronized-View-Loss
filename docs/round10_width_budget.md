# Round 10: the simple width reallocation did not transfer

The [pre-score protocol](round10_width_protocol.md) compared one shared width,
sign-specific split-conformal widths, and sign-specific widths normalized to
the same mean width as the shared baseline. Model centers and the synthetic
parents did not change. We used the original 256 training and 192 calibration
parents per root (64 residuals per sign) and retained all 160 test parents
per direction and root. Kuramae and Hongo use the same simulation seed roots,
not a larger population of independent people. The original pooled scores
reproduce Round 07/08 within 1.07e−14 in reported units; 19 tests pass.
Single-thread cloud runtime: 7.58 s.

## Matched mean width versus pooled, informative speed-proxy on mapped shapes

All comparisons below use mean width 3.818 m. Values for coverage are percent,
with changes in percentage points. Positive interval-score changes are worse.

| Site / direction | Sync coverage pooled → matched | Minimum single-offset coverage pooled → matched | Aggregate coverage change | Proper interval-score change (m) |
| --- | ---: | ---: | ---: | ---: |
| Kuramae forward | 84.58 → 86.46 | 83.13 → 81.25 | −0.30 | +0.082 |
| Kuramae reverse | 87.50 → 87.71 | 84.38 → 83.13 | −0.49 | +0.068 |
| Hongo forward | 80.83 → 85.00 | 78.75 → 77.71 | +0.65 | +0.084 |
| Hongo reverse | 76.04 → 79.17 | 72.71 → 72.29 | +0.25 | +0.130 |

Both signed offset-group coverages decline for each row. All four aggregate
coverage-change bootstrap intervals contain zero; all four interval-score
change intervals are positive. For example, Hongo forward's score worsens
by 0.084 m [0.041, 0.127]. The same interval-score direction appears for all
prespecified table strata, including matched straights and the null view;
the straight controls are duplicate setups across sites and should not be
counted twice as evidence. The null proxy provides no robust indication
that repartitioning the width helps. In the informative world, plain
sign-specific conformal improves average coverage in all four mapped
direction strata, but raises average width from 3.818 to 3.958 m
(+0.140 m), so it does not meet the equal-budget objective. Compare all
three versions using the JSON rather than choosing test winners.

Thus this sign-only recalibrator moves protection to the synchronous arm
at a cost to offsets, and fails the prespecified no-width-increase
comparison. It is not a successful practical remedy and does not negate
the conditional-uncertainty oracle in Round 09. All results concern
simulator data; no off-simulation calibration claim is supported.

```sh
python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pmsd.width_budget \
  --kuramae results/round06_kuramae_geometry.json --kuramae-prior results/round07_map_pilot.json \
  --hongo results/round08_hongo_geometry.json --hongo-prior results/round08_hongo_pilot.json \
  --out results/round10_width_budget.json
```

[Full scores and paired bounds](../results/round10_width_budget.json).
Geometry: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), ODbL 1.0.
