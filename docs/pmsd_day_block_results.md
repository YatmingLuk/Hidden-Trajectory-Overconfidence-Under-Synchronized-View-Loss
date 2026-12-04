# D2 result: site/day resampling and S9 descriptive readback

The [D2 protocol](pmsd_day_block_protocol.md) was exercised on fixed
fixtures. At 20,000 replicates, identical cells gave identical bounds under
shared day draws. The test retained 48 simultaneous intervals in the
declared family, including an absent cell; it distinguished trip weighting
from flat offset or day weighting. The thin cell had 2,171 empty resamples.
It retained the descriptive estimates and returned no intervals, rather
than resampling only successful draws. Participants assigned across days,
mixed signs, and insufficient family-tail resolution were rejected or
reported as unavailable. 58 regression tests passed.

A separate descriptive reread of the existing [ULISS R18](round18_uliss_moving_results.md)
arm means uses the card's width/error cross-product rather than treating
proper interval score as a substitute. Delta below is sync minus offset.

| Shifted mask | Nominal delta C (pp) | Nominal delta E (m) | Nominal P (m²) |
|---|---:|---:|---:|
| Earlier | -2.08 | -0.265 | +0.894 |
| Later | +18.22 | -0.092 | +0.356 |

Only the earlier-mask **+1 s label stress** row, out of six sign-by-label
rows, shows all three *raw directions* predicted by the card: -16.07 pp,
+0.078 m, and -0.386 m². These are non-neural two-person convenience
measurements and deterministic clock perturbations; they provide no
decision intervals, minimum effect thresholds, or proof/falsification.
The direction change shows why measurement qualification matters for the
scientific outcome, and why the baseline or raw directions alone must not
be promoted to the main finding.

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests
python -m scripts.uliss_s9_readback results/round18_uliss_moving_score.json
```
