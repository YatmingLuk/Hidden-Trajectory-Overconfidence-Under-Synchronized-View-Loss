# F26: frozen quantile sequence models on archived real walks

**IdeaSpark check.** F25 verified the source-only architectures on
constructed data. F26 tests both architectures on the existing real
phone position/inertial and independent-reference record pipeline.
Hold midpoint, measured chord, equal count masks and offset support
fixed across models and versions; do not fit any target-walk labels.
Unlike F23, this is not a target-label allocation experiment.

## Data and procedure

Use the archived [Vienna support](round16_vienna_real_scores.md) and
[ULISS moving-start and static](round18_uliss_moving_results.md) cohorts
under the exact [F09](pmsd_real_neural_pilot.md) symmetric-offset
construction and projection. Source fit: 28 windows across three
Vienna records, source training examples weighted first by rig,
then window, then arm and offset. Separate ULISS S1 calibration:
9 windows in two passes of one participant. Held-out ULISS S2 labels:
26 windows in three passes of one different participant. No
participant/date independence claim beyond the documented source
groups; no test window or label enters fitting or calibration. These
are previously examined archives, not a prospective holdout. The
independent foot-mounted reference is not a certified handset
position label.

Verify original ULISS archive and README hashes and the Vienna member
manifest and hashes. Reuse the F09 cell payload and feature scaling.
Train each of the two F25 architectures at three seed initializations
with the same inputs, 80 full-batch AdamW steps, same objective and
compute configuration. Sort each quantile triplet and add one fixed
S1 weighted empirical pad to both bounds. Run separately trained
A-only controls (remove B values and visibility) and a chord-midpoint
control, which cannot respond to the B-mask shift. Score each sign by
averaging offsets within a window, then windows; scores are also
reported separately by pass. We did not tune a radius on S2 or pick
a better seed.

## Observed

- **Raw, pooled over the 26 windows:** five of six fits had zero
  synchronized-minus-shifted coverage contrast for both signs.
  One Transformer seed had 61.54% synchronous coverage, versus
  63.46% earlier and 65.38% later. Median-prediction MAE was higher
  by 0.015 and 0.057 m and intervals were slightly narrower, giving
  the three hypothesized directions in that seed only.
- **After the frozen S1 pad:** all six full models covered all tested
  windows/offsets in both arms. The additive pads were 9.68–10.40 m
  per side (mean synchronous widths 23.44–28.52 m), so the zero paired
  coverage contrast is a ceiling effect,
  not independent evidence of calibration at precisely 90%, nor
  evidence that masking never affected predictions. The median's
  predictions and MAEs are unchanged by padding. Both controls
  passed paired-invariance checks.
- Repeated execution reproduced every numeric output exactly. Only the
  six model/seed configurations, not six independent cohorts,
  are compared. The (26) test windows come from one person. These
  descriptive scores neither establish nor falsify the S9 joint
  prediction. They reproduce the reason F09's small-calibration
  overcoverage matters even when the planned sequence architectures
  replace the MLP.

**Next decision.** Verify whether this same frozen calibration still
saturates on the already hash-verified Tampere support, with the
physical walks and co-carried phones kept separate. It can distinguish
one archive's ceiling from a wider tendency without tuning on either
test archive. It cannot supply missing metro measurements. Do not
add more training splits within the same person to claim replication.

```sh
# Obtain the exact archived Vienna and ULISS inputs as in the linked records.
python -m scripts.pmsd_native_sequence_pilot --uliss ../native/uliss \
  --archive ../native/uliss.7z --readme ../native/uliss-readme.txt \
  --vienna ../native/vienna > /tmp/pmsd_native_sequence_pilot.json
```

[Full grouped scores and diagnostics](../results/pmsd_native_sequence_pilot.json).
