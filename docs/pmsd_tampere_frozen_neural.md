# F12: frozen neural pilot on the matched Tampere walks

The [F11 specification](pmsd_tampere_shared_support.md) was committed as
`df75c978ba9fbf98b3bd9ce6a615b4cc5dba5b8f` before model scoring. Rebuilding from the fixed
Vienna training records reproduced the F09 weights and previously
recorded ULISS S1 padding files by SHA-256. Nothing was fitted or
selected using Tampere. All 46 shared fixed-reference windows and
312 shared signed offsets were scored on each phone, by walk. These
are two backpack walks on a single date. The phone-derived coordinate
frames differ even when the rover point and times match.

## Full model: signed comparisons

Coverage and error contrasts below are synchronized minus shifted. Two
numbers in a cell are earlier / later. A 90% nominal interval is not
assumed calibrated; report actual coverage and proper score in the JSON.

| Same walk / device | Raw coverage Δ (pp) | MAE Δ (m), unchanged by padding | S1-padded sync coverage | S1-padded coverage Δ (pp) |
| --- | ---: | ---: | ---: | ---: |
| S3 / Pixel 7 | −13.13 / −5.56 | +0.199 / +0.132 | 100.00% | 0.00 / 0.00 |
| S3 / OnePlus Nord 2 | −0.76 / −0.76 | +0.208 / +0.169 | 78.79% | +0.76 / −0.76 |
| S4 / Pixel 7 | 0.00 / 0.00 | −0.365 / −0.152 | 100.00% | 0.00 / 0.00 |
| S4 / OnePlus Nord 2 | −5.77 / 0.00 | −0.077 / −0.045 | 100.00% | 0.00 / 0.00 |

All four raw S3 phone-by-sign comparisons match the **directions** of
lower coverage, higher point error and relatively insufficient width.
None of the S4 comparisons does: point MAE decreases for all four.
On S3 the magnitude of the raw coverage contrast is very different
between phones despite their shared motion and matched offsets. The
raw mask-only control has no coverage gap on either S3 phone, and its
S3 MAE changes are only +0.003 to +0.014 m versus +0.132 to +0.208 m
for full. A-only is invariant in all arms. This makes a mask-only
explanation less plausible for these fitted controls; the full and
mask-only models have separate learned parameters and do not isolate
the causal effect of acceleration at fixed weights.

The F10 coverage ceiling does not transfer uniformly. With exactly the
same S1 pad, S3 OnePlus synchronous coverage is **78.79%** despite a
mean 19.29 m interval; S3 Pixel reaches **100%** at 19.34 m. The raw S3
sync MAEs are 6.33 m and 2.04 m, respectively, despite the common rover
walk. This is acquisition and frame sensitivity, not a comparison of
hardware quality or proof that a source-independent calibration rule
will work. No formal inference, replication claim about people, or
qualifying metro result follows. The informative next separation is
phone-derived frame versus sensor contents on the already matched
windows, not another target-dependent pad choice.

## Reproduce

Follow F11 extraction and the original Vienna extraction from F09.
The script checks the F11 data hashes and matched denominators, rebuilds
the fixed weights from Vienna only, and refuses nonidentical weights or
pads. All 74 existing tests pass. Only aggregates are published.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_tampere_frozen_neural \
  --vienna ../vienna --tampere ../tampere --out ../f12
```

[Aggregate scores and attribution](../results/pmsd_tampere_frozen_neural.json) ·
[Script](../scripts/pmsd_tampere_frozen_neural.py) · [Findings ledger](FINDINGS.md)
