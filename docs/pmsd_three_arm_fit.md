# F31: fit on all three IdeaSpark mask families, source only

F30 used six frozen predictors trained on continuous masks. The next
question is whether including exact-budget sparse patterns during
source training improves the sparse arm without trading away point
accuracy on the original continuous pair. Read the English IdeaSpark
S5/S6: the three evaluation families differ in arrangement, not target
choice; compare architectures on the same source recipes and preserve
the held-out protocols.

The source-only preflight reproduced all 28 F26 Vienna fit windows
(5, 14 and 9 by rig) and each admits one exact sparse draw with both
views originally observed at the target. Freeze a new recipe before
examining its held-out results. Keep the old continuous objective
relative weights and allocate 1/3 of each window's training weight to
one exact sparse draw: sync 1/3, earlier 1/6, later 1/6 and sparse 1/3.
Keep rig/window weights, architectures, seed initializations, optimizer,
80 full-batch updates, feature scaling and target unchanged. A paired
recipe comparison changes training mix, not the input budget in any
single condition. Full-batch updates process one extra layout per
source window in the three-arm recipe; training FLOPs are therefore
not identical.

Apply the same continuous-arm S1 calibration rule to each newly
fitted candidate using the original nine calibration windows; do not
reuse a numeric pad from a different fitted predictor. Evaluation
uses the exact F27 continuous support and the F29 fixed sparse ranks,
same clocks, endpoints, target and support. Report raw and calibrated
point/interval scores and new-minus-old changes. These cohorts have
been examined in previous rounds; this is a recipe diagnostic on a
held-out archived split, not prospective validation. Keep the original
frozen scores and the S8 reference reveal separate.

## Observed on the prior Tampere support

Differences below are three-arm fit minus the original continuous-only
fit, averaged equally over the six model/seed configurations and four
walk/device panels. Positive coverage changes are better for the raw
undercovered intervals here; negative error and proper-score changes
are improvements. These are descriptive comparisons.

| Test pattern | Raw coverage change (pp) | Median MAE change (cm) | Fits/panels with lower MAE | Change in padded proper interval score (m) | Fits/panels with lower padded score |
| --- | ---: | ---: | ---: | ---: | ---: |
| Synchronous | −1.34 | −6.98 | 17/24 | −0.84 | 24/24 |
| Earlier shifted | −1.27 | −4.60 | 19/24 | −0.78 | 23/24 |
| Later shifted | −2.23 | −8.32 | 17/24 | −0.96 | 24/24 |
| Sparse, fixed draw | −2.68 | −9.01 | 17/24 | −1.18 | 24/24 |

Mean padded sparse width falls by 1.07 m with mean coverage
change +0.13 pp. The new pads still range from 9.54 to 10.50 m per
side. Continuous-arm paired coverage contrasts are zero after
padding under both recipes. Before padding the number of
fit/panel/sign cells in all three hypothesized relative directions
changes from 7/48 to 6/48. Thus the new source recipe improves the
average error/interval trade-off here without systematically
strengthening the hypothesized synchronicity contrast. Seven of
24 sparse-panel MAEs increase; the mean is a summary, not a uniform
improvement across tested fits.

Next compare the two fixed recipes on the archived ULISS S2 continuous
pairs (who did not contribute to fitting or S1 calibration). That
tests whether the point-error/interval trade-off generalizes to the
other native walk acquisition without reopening the mask choices.

```sh
python -m scripts.pmsd_vienna_sparse_fit_support --vienna ../data/vienna
python -m scripts.pmsd_three_arm_fit --vienna ../data/vienna --tampere ../data/tampere \
  --uliss ../data/uliss --archive ../data/uliss.7z --readme ../data/uliss-readme.txt
```

[Source preflight](../results/pmsd_vienna_sparse_fit_support.json) ·
[Grouped scores and new-minus-old changes](../results/pmsd_three_arm_fit.json).
