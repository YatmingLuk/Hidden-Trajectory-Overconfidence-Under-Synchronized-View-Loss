# F27: fixed interval calibration under a second acquisition

**Alignment check.** Re-read the English IdeaSpark, technical detail, and
findings through F26/D06. IdeaSpark S6–S8 holds the predictor and its
source calibration fixed during a paired, same-target comparison and
repeats it on a second acquisition. F26's 100% coverage on S2 leaves a
specific question: does its calibration still yield complete coverage on
a second set of measured walks, at the same width cost? The earlier
target-label allocation experiments remain a separate question.

## Fixed replay

Use all 33 S3 and 13 S4 fixed-reference (Q=1) windows, the 312 common
signed offsets across those windows, and both co-carried phones in the
[archived support](pmsd_tampere_shared_support.md). Retain each phone's
original-position endpoint chord; score the same projected rover
midpoint on that phone in every arm. Hold position inputs unchanged,
move the contiguous inertial mask at matched raw-row and occupied-cell
budgets, and report sign-specific contrasts, weighting offsets equally
within a window and windows equally within a walk. Keep phones and
walks separate; these are two backpack walks on one date.

Regenerate the same 12 F26 fits (2 architectures, 3 initializations,
full/A-only) using Vienna only. Require exact equality to the archived
ULISS scores and empirical pads for each regenerated fit before
replaying on Tampere. Take the exact regenerated S1 pad, add it to
each bound unchanged, and report coverage, width, mean absolute error
of the predictive median, and proper interval score. No Tampere label
enters fitting, calibration or model selection. Record state hashes,
the within-phone A-only invariance check, and full raw/padded results.
As in F26, three directional signs are descriptive; S9 requires
prespecified thresholds and an independent day-level design.

## Finding: the same pad has different value across records

All 12 regenerated model/variant outputs match F26 exactly, including
the unmodified calibration pads. The underlying Tampere member hashes
and common window/offset counts reproduce the archived support. Across
the six full fits, nominal 90% intervals yielded:

| Walk / acquisition | Raw synchronous coverage | After fixed S1 padding, both arms and signs | Mean synchronous width after padding |
| --- | ---: | ---: | ---: |
| S3 Pixel | 36.36–51.52% | 100% | 23.75–28.31 m |
| S3 OnePlus | 9.09–18.18% | 87.88% | 23.73–28.25 m |
| S4 Pixel | 46.15–92.31% | 100% | 23.49–28.32 m |
| S4 OnePlus | 61.54–69.23% | 100% | 23.58–28.20 m |

The fixed padding reproduced complete coverage in three of the four
walk-by-phone records. S3 OnePlus remained 2.12 percentage points
below nominal, at similar widths. The proper interval score
**improved in both arms in all 12** S3 OnePlus fit-by-sign comparisons.
Across the other three records, both arms' scores worsened or tied
in 35 of 36 comparisons, with one mixed case. This locates a concrete
benefit of padding on one acquisition and a width cost on the others.

Before padding, 7 of 48 full-fit, walk, phone and sign cells had the
three hypothesized relative directions. After padding, coverage
differences were zero for all 48 cells, while median MAE differences
were unchanged. A-only paired scores were invariant. These are
descriptive results over the fixed Tampere support and its two
phone-defined chord projections. The similar-width example compares
two acquisition/frame combinations of the same S3 walk, not independent
participants or an isolated hardware effect.

**Next question from IdeaSpark S8.** With weights, pad and scored
midpoint frozen, test the independent-reference positive control:
insert one time-aligned nearby measurement on each side, leave the
midpoint hidden, and ask whether the predicted median moves closer
to that midpoint. This separates response to known local evidence
from the interval-width effect documented here. Freeze eligibility
from reference support before scoring this distinct intervention.

```sh
# Reproduce the already documented F26 Vienna and ULISS inputs first.
python -m scripts.pmsd_tampere_shared_support --raw ../native/tampere \
  --out ../native/f11.json --download
python -m scripts.pmsd_tampere_sequence_replay \
  --vienna ../native/vienna --uliss ../native/uliss --archive ../native/uliss.7z \
  --readme ../native/uliss-readme.txt --tampere ../native/tampere \
  > /tmp/pmsd_tampere_sequence_replay.json
python -m unittest discover -s tests -q
```

Reproduction used PyTorch 2.8.0+cpu. All 80 discovered tests passed.
See the [aggregate score file](../results/pmsd_tampere_sequence_replay.json).
