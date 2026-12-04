# F18: fixed observations do not identify hidden-target informativeness

**From F17.** The amount of visible inertial variation is not the same
as its relationship to the missing position. [F02](round09_gaussian_oracle.md)
already demonstrated a reversal when sensor reliability changes. This
witness asks the stronger negative question: can a difference survive
even with the **joint law of all measured inputs** held fixed, such that
an observer cannot infer which risk ordering holds from those inputs
and masks alone? It is intentionally not another naturalistic
walking simulator or a new trained-model benchmark.

Use the same 24-step grid geometry, target-cell lock and equal-budget
B masks (synchronous and two mirrored 2-cell shifts) in all worlds.
A is a single summary of fixed retained position-side observations;
it does not contain the target. Generate independent standard normals
A, all B cells, and e. Define the abstract target as
(Y=0.4 A + r^T B + 0.8 e), where the coupling vector has fixed
squared norm 0.36. Coupling is supported either on the cells restored
by the later shift, the cells restored by the earlier shift, or on
the union of cells removed by the two shifts. The same A, B, and e
draws are reused across worlds. Targets can differ across worlds but
are identical across masks within each world; the joint marginal
law of A and Y is identical across worlds. The dimensionless target
tests identifiability, not a claimed distribution of pedestrian
positions. No hidden cell is read by a predictor. Both predictors
use the exact conditional center of the corresponding world and mask;
their interval widths differ. Hence this experiment does not identify
which world describes a real transfer and does not simulate a model
that learns the world from unlabelled inputs.

Given visible set K, the conditional variance is (1-\sum_{j\in K}r_j^2).
Compare a single 90% normal radius based on the common A-only variance
(1) with a correctly mask-conditioned 90% radius. Observe that even an
oracle center cannot repair an inappropriate width. The nominal
fixed width is not claimed to be a fitted or pooled calibrated width.

| Hidden coupling placement | Fixed-width coverage Δ earlier / later (pp) | Point MAE Δ earlier / later (normalized units) | Mask-conditioned coverage Δ |
| --- | ---: | ---: | ---: |
| Later shift restores it | 0 / −6.02 | 0 / +0.1596 | 0 / 0 |
| Earlier shift restores it | −6.02 / 0 | +0.1596 / 0 | 0 / 0 |
| Both shifts remove some of it | +2.95 / +2.95 | −0.0842 / −0.0842 | 0 / 0 |

Differences are synchronous minus shifted, positive MAE means
synchronization is worse. Exact population results were checked on
200,000 common draws per world. Both exact posterior-width arms cover
at 90% in each world; the point ordering is unchanged by width
correction. These results are not coverage estimates of the F09 model.

**Decision.** In this construction, unlabelled sensor input, its
covariance, mask geometry, and observation counts cannot distinguish the
worlds; independent targets are essential to learn or validate relevant
coupling. This specifies a useful design for a learned mechanism
comparison: train and calibrate on labelled groups with known coupling
regimes, then test conditional uncertainty under a held-out change in
coupling when the observed input law does not change. Report when an
unlabelled adaptation rule cannot know the regime. Keep Shanghai
route-based stress distinct from calibration and held-out physical labels.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_target_coupling_witness \
  --out results/pmsd_target_coupling_witness.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

[Analytic and simulated results](../results/pmsd_target_coupling_witness.json) ·
[Reproduction script](../scripts/pmsd_target_coupling_witness.py) ·
[Findings ledger](FINDINGS.md).
