# F30: robustness to the exact sparse-mask draw

**Alignment.** IdeaSpark S5 scores the sparse arm conditional on one
preregistered per-window draw. F29 supplies that result. This separate
sensitivity analysis asks whether F29's qualitative result is particular
to the chosen rank. It neither replaces F29 nor changes any continuous
offset results.

Hold all 46 physical windows, 92 device-window rows, the exact raw and
occupied-cell budgets, hidden midpoint, phone endpoints, model states
and calibration pads fixed. Repeat the uniform rank selection with four
extra deterministic salt values (1–4) in addition to F29's unchanged
rank (0). Every fit uses the same draw for a given phone/window. Report
every draw; there is no selection of a more favorable rank. Draw 0
reproduces every F29 score exactly.

- Sparse placement improves mean absolute error of the predicted median
  in **19, 18, 17, 18 and 19 of 24** repeated fit-by-panel comparisons,
  respectively. The same **17/24** improve on all five draws. Across
  the 30 S4 OnePlus fit-by-draw comparisons, reductions range from
  **4.0 to 37.4 cm**.
- Raw proper interval score favors sparse placement for the same
  **17/24** comparisons on all five draws. With the original S1 pad,
  it favors sparse in **9–11/24** across draws; eight comparisons are
  favorable on all five.
- After padding, all five draws retain identical sparse and
  synchronous coverage, with 100% on three walk/phone panels and
  87.88% on S3 OnePlus. Point accuracy varied even at that coverage
  tie. The findings are conditional on these two archived walks and
  the five exact ranks, not unrelated test samples or an estimate of
  the population of rank effects.

**Next step on the original card.** Check whether the Vienna fitting
pool has exact S5 support. The F29/F30 models saw continuous masks
during source training. If the source supports all three mask arms,
freeze a pooled training-arm recipe on Vienna and evaluate on the
existing held-out records without choosing recipe parameters from
their scores. Preserve the F29 fixed-draw score as the comparator.

```sh
python -m scripts.pmsd_tampere_sparse_draw_sensitivity \
  --vienna ../data/vienna --tampere ../data/tampere \
  > /tmp/pmsd_tampere_sparse_draw_sensitivity.json
```

[Grouped scores for each draw](../results/pmsd_tampere_sparse_draw_sensitivity.json).
