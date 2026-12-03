# Round 02: end-to-end neural CPU diagnostic on constructed data

Two worlds, identically generated train/calibration/evaluation panels (240/80/120 independent
synthetic draws per world, split generator seeds 111/222/333). Training seeds 11, 29, 47 reuse
those same panels: these are training-seed sensitivities, not independent dataset replications.
The informative world includes a signed latent excursion; the second stream carries noisy
derivatives of that excursion. In the null world the second stream is independent noise.
Absolute position is recovered by adding the shared linear endpoint prediction to a predicted
residual. The scalar nonnegative shared calibration adjustment uses both continuous arms,
weighted equally; it is not a finite-sample or mask-conditional coverage guarantee. Sparse
scores are descriptive, conditional on one seeded legal draw per trip, not a third primary contrast.
This run used 3 CPU threads, 12 epochs, PyTorch 2.7.1+cpu; 36.6 s end-to-end and about 407 MiB process
peak RSS. Transformer/biGRU differ in parameter count (6267 versus 4131); comparisons across
architectures are descriptive; within an architecture all arms use the same frozen weights.

## What happened
All pairwise differences below are synchronous minus shifted, averaged over training seeds,
with offset signs kept separate.

| World | Model | Shift sign | Coverage, pp | Width, m | Point absolute error, m |
|---|---|---|---:|---:|---:|
| Informative | Transformer | negative | +1.81 | +3.50 | +2.45 |
| Informative | Transformer | positive | -1.22 | +2.76 | +1.95 |
| Informative | biGRU | negative | +6.32 | +0.10 | +0.29 |
| Informative | biGRU | positive | +2.83 | +0.02 | +0.05 |
| Null | Transformer | negative / positive | -0.28 / -0.61 | -0.01 / -0.01 | +0.001 / +0.001 |
| Null | biGRU | negative / positive | -1.18 / -1.28 | -0.01 / -0.01 | +0.001 / -0.001 |

Endpoint control exactly invariant under both signs on every trip. The informative fixture
demonstrates a real learned point-error response (largest for the Transformer) but **does not
consistently show lower coverage without widening**. No significance claim, frozen-design
inference, field estimate, or cross-dataset replication. Do not tune the scoring grid or filter
negative results to manufacture the expected pattern. Separate the constructed data contrast
from evidence about real pedestrian trajectories. The notes, raw scores and manifest refer only
to synthetic worlds.

```sh
python -m pmsd.synthetic --out /tmp/pmsd-r02 --epochs 12 --threads 3 --seeds 11 29 47 --sizes 240 80 120
```
