# F32: repeat the F31 comparison on the archived ULISS S2 pairs

**Alignment.** IdeaSpark S6–S8 separates source fitting and
calibration from paired held-out scoring. F31's three-arm source
recipe lowered Tampere mean errors. Repeat the comparison for the
three continuous test conditions on the already documented S2
support; this checks the unchanged calibration comparison against
a second measured source, without selecting candidate settings
from either test cohort.

Regenerate and hash-match the six F31 fitted states and reproduce
their exact numerical S1 pads. The 28 Vienna fit windows and nine
ULISS S1 calibration windows remain as before. The S2 evaluation
uses all 26 known supported windows across three passes (7, 7 and 12)
of one different participant. Midpoint, endpoint construction,
eligibility, signed offsets, weighting and interval scoring are the
F26 procedure; F26's archived continuous-only results supply the
baseline. This is a replay of a known cohort.

| Continuous condition | Raw coverage change (pp) | Change in predictive-median MAE (cm) | Change in raw interval score (m) | Change in padded interval score (m) |
| --- | ---: | ---: | ---: | ---: |
| Synchronous | −3.85 | −5.93 | −0.002 | −0.76 |
| Earlier shifted | −2.24 | −8.08 | +0.019 | −0.71 |
| Later shifted | −4.81 | −0.66 | +0.110 | −0.87 |

Changes are three-arm minus continuous-only, averaged over the six
fits. The mean point-error improvement has the same direction as on
Tampere, but only 3/6 fits improve for the later shift. After S1
padding, both training recipes cover 100% on this cohort. The
calibrated proper score improves in all six fits for each of the
three continuous patterns, entirely through the narrower intervals
(mean widths still exceed 20 m). Raw proper scores are broadly similar
with a small adverse later-shift change. The comparison characterizes
the accuracy/width trade-off on the measured support; it tests
neither a tuned target calibration nor a new realized metro transfer.

**Next diagnostic on the original RQ.** Audit the source-only
nonconformity tail in S1 at the level of its two physical passes
and its exact scoring weights. The goal is to establish which
observations determine the very large frozen pads and direct
subsequent calibration-data collection, not to choose a smaller pad
on either held-out dataset.

```sh
python -m scripts.pmsd_three_arm_fit_uliss --vienna ../data/vienna --uliss ../data/uliss \
  --archive ../data/uliss.7z --readme ../data/uliss-readme.txt
```

[Grouped S2 scores](../results/pmsd_three_arm_fit_uliss.json).
