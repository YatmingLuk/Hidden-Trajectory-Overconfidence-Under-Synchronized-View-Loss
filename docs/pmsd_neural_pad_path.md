# F10: where the coverage contrast saturates in F09

This follows [F09](pmsd_real_neural_pilot.md): all adjusted coverages
were 100%, but that can hide sensitivity before the intervals get very
wide. Here all weights, S1 calibration, S2 labels, windows, masks and
point predictions are unchanged. Hash-check the F09 weights and
calibration files. For each original interval, the smallest symmetric
pad needed for inclusion is `max(0, lower − y, y − upper)`. Enumerating
the resulting breakpoints gives exact coverage as a function of a common
pad, averaged over offsets and then windows. No optimization or refit.

| Model | Pad for all evaluated S2 intervals to cover (m per side) | S1 pad (m per side) | S1 pad minus S2 saturation boundary (m per side) |
| --- | ---: | ---: | ---: |
| Full | 3.721 | 8.373 | 4.651 |
| Mask only | 3.474 | 10.637 | 7.162 |
| A only | 3.296 | 9.474 | 6.178 |

Half of the actual S1 pad already gives 100% coverage in every arm for
every variant. For the full model, before the plateau the sync-minus-shift
coverage contrast ranges from −9.62 to +3.85 pp (earlier), and −4.81 to
+5.77 pp (later), depending on width. The earlier contrast stays at zero
after 3.413 m, before the three-arm saturation boundary; the later contrast
does so only once all arms cover. A-only has exactly zero contrast at
every breakpoint. The no-pad and S1-pad endpoints reproduce F09, so this
is not a score-path or rerun disagreement.

**Decision.** The calibrated zero sits on a long ceiling and is neither
evidence of no mask effect nor a useful real-data estimate of how the
contrast would behave at an informative width. A single calibration
person can produce pads that overshoot markedly on the only other person.
The calibration CDF gives each of nine two-sign windows 1/9 of its weight.
Seven of those windows are from one traversal. A single window has more
total weight than the 10% upper-tail budget (distributed across that
window’s arms); this is a design sensitivity, not evidence that one
particular window determined the observed adjustment.
The diagnostic boundary uses S2 outcomes; it is not a valid replacement
pad, training input or tuning target. The defensible next independent
input is a broader calibration and held-out cohort; keep the same frozen
model and controlled comparison rather than choosing a pad from S2.
This result concerns this pilot and does not contradict formal S9
falsification when the formal inference assumptions are met.

```sh
# Regenerate F09 in ../f09 using the linked recipe, then:
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_neural_pad_path \
  --uliss ../uliss --archive ../uliss.7z --readme ../uliss-readme.txt \
  --frozen ../f09 --out results/pmsd_neural_pad_path.json
```

[Aggregate replay](../results/pmsd_neural_pad_path.json) ·
[Script](../scripts/pmsd_neural_pad_path.py) · [Findings ledger](FINDINGS.md)
