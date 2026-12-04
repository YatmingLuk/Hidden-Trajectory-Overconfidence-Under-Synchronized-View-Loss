# F09: feature-compatible neural pilot on physical records

The [frozen protocol](pmsd_real_neural_protocol.md) was committed as
`79e9227a74e762dfcaf1fd348e8cc95ef4db3b2a` before fitting. The model was
newly fitted to the F08 measured features; no R02 weights were used.
Vienna fit: 28 windows over 3 instrumented sessions. ULISS adjustment:
9 windows from S1. ULISS test: 26 windows, all S2, across 3 traversals.
S2 is held out of this fit and adjustment, but has been analyzed with
other predictors already. Counts are windows, not independent people.
Weight parameters were written before reading S1, and S1 adjustments
before constructing the S2 test panel. No test tuning or S9 inference.

## Results on S2

Contrasts are sync minus shifted. Coverage is a percentage, coverage
differences are percentage points; width, MAE and interval score are
metres. Raw = before the S1 padding. The JSON reports both arms and all
scores, including the frozen static and moving subsets.

| Model | Raw sync coverage | Raw coverage Δ earlier / later | MAE Δ earlier / later | S1 pad per side | Adjusted sync width | Adjusted coverage, all arms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full | 23.08% | −3.85 / 0.00 pp | +0.0280 / +0.0128 | 8.373 | 19.111 | 100% |
| Mask only | 34.62% | +1.92 / +0.96 pp | −0.0075 / −0.0077 | 10.637 | 24.167 | 100% |
| A only | 34.62% | 0.00 / 0.00 pp | 0 / 0 | 9.474 | 22.056 | 100% |

A-only was invariant for every pair. Full versus mask-only differs in both
raw paired directions, but also differs in the fitted parameters. The full
model's synchronous point MAE was 2.450 m, versus 2.319 m for mask-only and
2.289 m for A-only. There is no measured accuracy improvement from adding B
here. The raw full/earlier cell has three predicted directions (coverage
−3.85 pp, MAE +0.028 m and cross-product −0.421 m²), but the coverage drop
is confined to the 12 static-start test windows. The raw proper score
worsens there and in the pooled earlier comparison (+0.891 m pooled).
The later cell does not show a coverage loss. This is not a formal or
practical-threshold decision.

The common S1 pad takes Full from 2.366 to 19.111 m mean sync width and
all compared arms to 100% coverage. At that pad the full-model
center/half-width coverage attribution is identically zero, and interval
score changes simply track width because all targets are covered. This is
coverage **saturation**, not evidence of transferred calibration or of a
condition-specific mechanism disappearing. The disproportionately broad
intervals are visible only because absolute widths accompany the contrasts.

**Consequence.** First establish whether the zero coverage contrast was
already present across plausible pads or appears only after coverage is
saturated. Follow with the same frozen weights, predictions and reference;
read the coverage curves as a sensitivity diagnostic, not as authority to
select a better pad on S2. A population claim still needs independently
supported calibration and test groups.

## Reproduce

Fetch the same sources as F08, verified by archive and extracted-member
hashes. CPU, NumPy, no third-party inference service. No raw observations,
individual predictions or fitted weights are published. The script writes
the weight and adjustment files locally in sequence and records both hashes
in the public result. The full suite passed (74 tests).

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_real_neural_pilot \
  --uliss ../uliss --archive ../uliss.7z --readme ../uliss-readme.txt \
  --vienna ../vienna --out ../f09
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -q
```

[Aggregate JSON](../results/pmsd_real_neural_pilot.json) ·
[Reproduction script](../scripts/pmsd_real_neural_pilot.py) ·
[Findings ledger](FINDINGS.md)
