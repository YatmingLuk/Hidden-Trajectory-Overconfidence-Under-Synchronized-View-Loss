# F25: masked Transformer and BiGRU, frozen before shift evaluation

After the [IdeaSpark alignment and native support review](pmsd_ideaspark_alignment_review.md),
return to the original **source-only** model comparison. The controlled
question is whether the F18 target-coupling witness remains visible to
learned sequence models, not whether a few-label adaptation rule works.

## Design

Generate 3,072 fit, 1,536 calibration and 8,192 test synthetic units
with disjoint draws for each of three fixed seeds. For every unit
keep the shared scalar A and the A-gap state fixed. Supply the retained
B cell values and visibility flag, with hidden values zero before model
input. The shared A scalar is an abstract endpoint summary, not a
sequence of raw position measurements. Both B masks delete 10 of 22
fully observed cells, hide cell 12, and move exactly two occupied cells
in each sign. Each arm scores the same target within a world. The
source, earlier-restores and both-remove worlds share the exact observed
test sequence; only the constructed target coupling differs. Each
Gaussian conditional oracle is evaluated with its world known; no
learner sees that identity.

Fit a one-layer Transformer and bidirectional GRU for an identical
18 epochs, batch 192, with the same data, minibatch orders, quantile
pinball loss, optimizer and input/output convention. Parameters are
2,707 and 2,211 respectively; inference cost was not matched. Do not
rank the architectures on this pilot. Sort outputs at inference and
widen both bounds by the same weighted empirical 90th-percentile
exceedance on the dedicated source calibration sample (synchronous
weight 0.5; each sign 0.25). Fit or select nothing on the shifted
test targets. Report raw and padded coverage (including departure
from 90%), median absolute prediction error averaged over units,
width, and proper interval score. By “MAE” here we mean the mean
absolute error of the predictive median, not the median of errors.
Keep the sign-specific coverage and error contrasts and the
width–error cross-product. Direction counts below use zero thresholds:
they are not IdeaSpark's S9 decisions or confidence intervals.

## Observed

| Test-world target coupling | Shift giving all three predicted directions in **all six** calibrated architecture/seed fits | Other sign |
| --- | --- | --- |
| Source, later restores relevant B | Later | Earlier is mixed: 3/6 (all BiGRU) |
| Alternative, earlier restores relevant B | Earlier | Later: 0/6 |
| Alternative, both shifts remove relevant B | Neither: 0/6 each | Neither |

For the earlier-restores world the Transformer has all three
directions in its first seed despite 90.55% synchronous and 91.17%
earlier-shifted coverage. Thus joint **relative** directions can coexist
with no synchronous undercoverage relative to nominal. A BiGRU seed
has 88.70% synchronous and 89.59% earlier-shifted coverage on that
same constructed world. The pattern depends on the predictor as well
as on which values the masks expose. In every seed and world the
shared-scalar endpoint control has exactly zero paired differences,
and the known-world oracle is within 1.5 percentage points of 90%
in every arm. These are checks on the benchmark, not field validation.

This is a small architecture and pipeline check on the controlled
mechanism. The held-out worlds are not new cities or independent
sensor datasets. The next informative modelling test is to vary
which temporal neighbors of the hidden position carry signal using
actual observed-mask patterns in an explicitly labelled hybrid, or
to use independent native groups if available. Do not continue
optimizing allocation alone or treat processed station video as
dual-view position/IMU data.

```sh
# Cloud CPU; Python 3.12 and PyTorch 2.8.0+cpu
python -m scripts.pmsd_sequence_architecture_pilot > /tmp/pmsd_sequence_architecture_pilot.json
python -m unittest discover -s tests -q
```
