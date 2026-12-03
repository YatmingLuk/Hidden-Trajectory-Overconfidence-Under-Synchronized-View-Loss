# Round 16: first no-fit scores on real kinematic records

The [protocol](round16_protocol.md) and code were committed before computing
any scores. [TU Wien April release](https://researchdata.tuwien.at/records/y6gxm-6mg51)
(Josef Dürnberger, CC BY 4.0): 19,436,223 archive bytes for nine specified
members. No raw tracks or per-window predictions are published.

All 31 previously eligible windows (6, 16 and 9 of 48 attempts) passed the
additional GPS endpoint and chord gates. Twenty-eight support both signs;
30 pass both reference-label stresses. All 250 supported shifted comparisons
passed masked-value invariance and A-only invariance. Median unadjusted
separation of nearest phone/quality-qualified rover points was
2.25–2.30 m across rigs; p95 discrepancy between consecutive projected and
ENU reference step lengths was below 0.001 m. These coarse checks do not
bound cross-device clock, location or target error. In particular, neither
the relationship between the published ITRF2020 epoch 2015 and handset WGS84
realizations nor the approximately 15 cm mounting offset was independently
calibrated. Model intervals condition on noisy measured endpoints as exact;
they need not achieve their nominal 90% coverage.

| Matched window set | Arm | Windows | Coverage | Width (m) | MAE (m) | 90% interval score (m) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Earlier B-hole shift | Synchronous | 29 | 69.84% | 3.719 | 1.505 | 9.537 |
| Earlier B-hole shift | Shifted | 29 | 31.64% | 3.753 | 2.619 | 24.790 |
| Later B-hole shift | Synchronous | 30 | 69.17% | 3.715 | 1.492 | 9.339 |
| Later B-hole shift | Shifted | 30 | 50.56% | 3.704 | 2.143 | 19.076 |

Averages are offset-within-sign, then window-within-rig, then equal rigs.
Counts are windows, not independent trials; earlier and later comparisons
are on their respective support, so they are not directly comparable arms.
The invariant A-only coverage was 64.35%, MAE 1.578 m; endpoint-linear MAE
was 1.653 m. These controls summarize the full eligible set, not each
specific shifted set. The two-view estimator uses **activity magnitude to
adjust variance**, not inertial displacement and not a neural predictor.

The pooled nominal differences (sync minus shifted) in coverage were
+38.21 and +18.60 percentage points. The later-shift difference actually
ran −56.00 points in rig 13 versus +36.25 and +75.56 points in rigs 24 and
33. On the unchanged 30 stable windows, nominal earlier and later
differences were +39.29 and +17.58 points, respectively; under −1 / +1 s
reference-label stress they were +38.99 / +6.55 and −6.92 / +39.63 points.
At common-target uncertainty of ±0.5 m, conservative bounds were
[+12.74, +56.70] and [−5.93, +42.56] points; ±1 m includes zero for both.
These are sensitivity scenarios, not confidence intervals or certified
measurement error bounds.

The diagnostic ran on real records. Under the preset heuristic, the
pooled coverage comparison was opposite to a synchronized-loss
overconfidence effect at nominal labels. These results do not establish
that the effect is absent in neural models, on a new population, or on
passenger trips. No model was trained, no participant-disjoint calibration
was performed, and neither the uncertainty stresses nor the three dated
rig records bridge the missing actual transfer domain. External validation
requires an openly reusable source with independently grouped people or
traversals, raw synchronized sensor views and independent midpoint
reference. Actual transfer claims additionally require the strict
street-transfer domain or an explicit, independently tested transport
argument; additional windows cut from these recordings do not supply it.

The first run stopped before emitting scores because the existing
count-only mask helper received NumPy arrays (ambiguous truth value).
Passing count placeholders, as in R15, corrected the interface without
changing the protocol. The rerun passed the gates and 32 tests passed.
No paid API, local machine or GPU was used.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.vienna_score --raw ../raw/vienna/score \
  --out results/round16_vienna_score.json --download
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

[Aggregate results and source manifest](../results/round16_vienna_score.json).
