# F33: locate the physical source of the frozen S1 calibration tail

**Alignment.** F32 found narrower padded intervals while both
recipes saturated on ULISS S2. IdeaSpark S6 sets one weighted
source-calibration exceedance quantile, before evaluation. Determine
which measured pass sets that number, without selecting a different
pad or examining any held-out predictions in this audit.

Rebuild the six continuous-only and six three-arm source fits; all
12 model hashes match their archived states. Recreate the exact
signed score weights. Each supported window-side has equal total
weight, split equally between synchronous and shifted conditions;
shift weight divides evenly over all supported offsets on that
side. Pool the exceedance max(0, lower − truth, truth − upper).
Record the provenance of the weighted 90% cutoff and of the mass
above it. Compare same-rule thresholds within each source pass as
an attribution only; those thresholds are not applied to test data.

**Observed.** The two S1 passes contribute 2 and 7 windows of one
person, respectively. Hence TEST_02 has weight 4/18 and TEST_03
14/18. Every full-pad cutoff, **9.54–10.50 m per side**, is a
shifted score from TEST_03. That pass also contributes all the
strictly-above-cutoff mass (1.5/18) in every fit. TEST_02's
within-pass quantile ranges from 6.68 to 6.98 m; TEST_03's ranges
from 9.59 to 10.69 m. All pooled values match the already scored
frozen pads exactly.

The repeated source of the upper tail is a single observed pass
under this weighting and small cohort, across both architectures
and training mixes. Reliable calibration evidence would add
independently measured traversals that characterize both mild
and difficult residual regimes. Keep TEST_03 and the existing
pad in the reported comparisons: this attribution describes where
calibration comes from and informs independent calibration data
requirements, rather than removing a hard example.

```sh
python -m scripts.pmsd_s1_calibration_tail --vienna ../data/vienna --uliss ../data/uliss \
  --archive ../data/uliss.7z --readme ../data/uliss-readme.txt
```

[Grouped cutoff provenance and weights](../results/pmsd_s1_calibration_tail.json).
