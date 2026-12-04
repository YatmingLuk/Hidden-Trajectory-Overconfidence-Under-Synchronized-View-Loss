# F13: separate inertial values from position-side acquisition

Follow [F12](pmsd_tampere_frozen_neural.md). The [fixed protocol](pmsd_tampere_crossed_inputs_protocol.md)
was committed before scoring as `fd5c72134dcecee812df6d66568f066f418be582`.
The exact F09 weights and old ULISS padding were hash-checked. Reused all
46 shared Q=1 windows and 312 signed offsets, with no fit, clock changes,
reference changes, or score-based offset selection. The native diagonal
scores reproduce F12.

For each physical window and signed offset, take A residuals, A validity,
phone chord and the target projection from the named A device. Exchange
only the B values and B validity using the same-time donor device in
its own matching mask. This does not create an independently observed
third sensor or third walking trip. The mask-only control repeats the
same intervention with all B values erased.

## Results

All 358 matched payloads per crossed direction had identical B-presence
flags, so this run exchanges B **values** at fixed availability. The
mask-only scores stayed exactly unchanged at fixed A. In S3 the median
difference in retained B values between devices was 0.208 m/s²; in S4
it was 0.677 m/s² (jointly present cells, repeated arms are not independent).

| Walk | A phone / B phone | Raw coverage Δ earlier / later (pp) | MAE Δ earlier / later (m) | Padded sync coverage |
| --- | --- | ---: | ---: | ---: |
| S3 | Pixel / Pixel | −13.13 / −5.56 | +0.199 / +0.132 | 100.00% |
| S3 | Pixel / OnePlus | −13.38 / −7.07 | +0.257 / +0.151 | 100.00% |
| S3 | OnePlus / Pixel | −1.52 / −0.76 | +0.226 / +0.175 | 81.82% |
| S3 | OnePlus / OnePlus | −0.76 / −0.76 | +0.208 / +0.169 | 78.79% |
| S4 | Pixel / Pixel | 0.00 / 0.00 | −0.365 / −0.152 | 100.00% |
| S4 | Pixel / OnePlus | −1.92 / 0.00 | −0.434 / −0.165 | 100.00% |
| S4 | OnePlus / Pixel | 0.00 / 0.00 | +0.018 / −0.003 | 100.00% |
| S4 | OnePlus / OnePlus | −5.77 / 0.00 | −0.077 / −0.045 | 100.00% |

Contrasts are sync minus shifted. The large S3 difference follows the
position side under either B donor. A B swap does move some scores, and
S4 OnePlus earlier MAE can reverse a small sign, so B is not irrelevant.
But B alone does not account for the S3 absolute padded gap or its
large difference in raw early-shift coverage. Consistently, the
F12 A-only model had 100.00% vs 81.82% absolute padded sync coverage in S3
while its *paired* mask contrasts were zero. A-only is separately fitted
and separately padded; that comparison is not a fixed-weight effect size.

**Decision:** test observed chord-frame substitution while both raw
sensor streams stay fixed. So far the A position measurements, endpoint
baseline, and scoring projection stay together; no attribution to the
coordinate frame alone is warranted. No new independent participants
or passenger journeys were observed.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_tampere_crossed_inputs \
  --tampere ../tampere --frozen ../f12 --out results/pmsd_tampere_crossed_inputs.json
```

Use the F11 matched archive and the weight/pad files produced by F12.
[Aggregate JSON](../results/pmsd_tampere_crossed_inputs.json) ·
[Script](../scripts/pmsd_tampere_crossed_inputs.py) · [Findings ledger](FINDINGS.md).
76 tests passed.
