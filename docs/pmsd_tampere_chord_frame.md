# F14: exchange the observed chord frame, not the sensor streams

The [protocol](pmsd_tampere_chord_protocol.md) was frozen with F13
in `9d1873e97c8348ee1465788053c404bedd6b4e3f` before this run. On each F11 window, retain
the original phone's A fixes and B observations, timestamps, masks
and flags. Project the A fixes and independently timed rover midpoint
onto either phone's observed start-to-end chord. The endpoint chord
and the baseline/target are therefore re-expressed together. Both
phones supply observed boundary fixes, not rover endpoints. The exact
F09 weights and original S1 pads are reused. Both native diagonals
reproduce F12; changing the chord cannot change B, input flags, or
the hidden-value mutation checks.

| Walk | Signal phone / chord phone | Raw coverage Δ earlier / later (pp) | MAE Δ earlier / later (m) | Padded sync coverage |
| --- | --- | ---: | ---: | ---: |
| S3 | Pixel / Pixel | −13.13 / −5.56 | +0.199 / +0.132 | 100.00% |
| S3 | Pixel / OnePlus | +1.77 / −1.52 | +0.125 / −0.024 | 90.91% |
| S3 | OnePlus / Pixel | −4.55 / −2.53 | −0.323 / +0.229 | 63.64% |
| S3 | OnePlus / OnePlus | −0.76 / −0.76 | +0.208 / +0.169 | 78.79% |
| S4 | Pixel / Pixel | 0.00 / 0.00 | −0.365 / −0.152 | 100.00% |
| S4 | Pixel / OnePlus | +5.77 / +3.85 | −0.299 / −0.040 | 100.00% |
| S4 | OnePlus / Pixel | +7.69 / −7.69 | −0.397 / +0.077 | 100.00% |
| S4 | OnePlus / OnePlus | −5.77 / 0.00 | −0.077 / −0.045 | 100.00% |

Contrasts are sync minus shifted, on the same matched windows and
offsets; one line is not one independent replication. In S3, keeping
the Pixel sensor streams and replacing only the chord flips the raw
earlier coverage contrast from −13.13 to +1.77 pp. The OnePlus S3
earlier MAE contrast changes from +0.208 to −0.323 m. The joint raw
signs survive in one of four S3 crossed cells, versus four of four
native S3 cells. S4 adds a joint-sign cell under re-expression where
none existed for native. Thus this measurement-frame choice can
change the qualitative answer even at fixed physical observations.

Switching to one common frame does **not** make the two phones agree:
on the S3 Pixel frame, padded sync coverage is 100% with Pixel signals
and 63.64% with OnePlus signals. This is a coupled endpoint/coordinate
effect, not proof that one chord is correct, nor that a frame change
alone explains all acquisition differences. Keep it a sensitivity, not
a rule for choosing the frame after observing scores. No weight update,
pad choice or new field evidence.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_tampere_chord_frame \
  --tampere ../tampere --frozen ../f12 --out results/pmsd_tampere_chord_frame.json
```

[Aggregate scores and controls](../results/pmsd_tampere_chord_frame.json) ·
[Script](../scripts/pmsd_tampere_chord_frame.py) · [Findings ledger](FINDINGS.md).
76 tests passed.
