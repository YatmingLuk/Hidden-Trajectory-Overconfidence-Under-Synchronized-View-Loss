# F16: what newly visible inertial values contribute at fixed masks

**Question from F12–F15.** Equal raw and occupied-cell B budgets do not
guarantee that shifting a mask in opposite directions reveals the same
information. Earlier cross-device tests also changed the device or frame.
Here, compare opposite signed shifts of each equal magnitude **within**
the same device, with the phone-coordinate frame, fixed A stream,
independent rover target, frozen F09 parameters and S1 adjustment held
constant. The question is whether revealing specific B feature values
contributes to the contrast. It is not a test of the entire causal
mechanism of motion or outdoor metro transfer overconfidence.

For each magnitude, identify the B cells newly visible relative to
synchronous. Measure both the number and the mean B norm-SD in those
cells. For each shifted input, replace only those newly visible values
with the median of the B values in cells retained in all three inputs
(sync and both shifts). The synchronous input remains native. Preserve
the raw-membership comparison made before the intervention, along with
all retained flags, A features and existing B values outside the changed
cells. The replacement supplies no hidden rows and uses no reference or
prediction. If the common support is empty, report it and omit both signs
from this particular comparison. Run the same weights on the native and
intervened inputs and compare signed score contrasts on identical cells.
These modified feature payloads are a diagnostic, not another real
sensor stimulus or a pure mask-only model. On the modified inputs, the
shift can still remove some B that sync had and the position of available
cells still differs. Norm-SD measures variation in acceleration magnitude;
neither high norm-SD nor a change in model output demonstrates additional
location information by itself.

Native full-model raw and adjusted F12 reports must first reproduce for
each walk, phone and sign. Report coverage, mean absolute error,
interval width and proper interval score, weighting magnitudes equally
within each window, then windows equally within a walk/device. Separate
these four device/walk analyses and keep both signs. No thresholds,
retraining, pad changes, pooling devices as independent observations, or
inference on strict transfer trips.

## Result

Re-fetched and hash verified the archived source members. Vienna rebuild
produced the identical weight and adjustment hashes. Native F12 and
ULISS S2 F09 score vectors reproduced at (10^{-10}) tolerance. No
opposite-sign pair lacked a common B cell; counts of newly visible
occupied cells matched in every opposite-sign pair. Tampere has 46
distinct windows over two walks on one date, measured by two phones;
ULISS S2 adds 26 windows across three passes by one participant. No
independent population sample size is inferred from these counts.

| Walk / phone | Windows / mirror magnitudes | Absolute earlier–later difference in mean restored norm-SD (m/s²) | Raw sync−shift coverage earlier/later, native → intervention (pp) | Raw sync−shift MAE earlier/later, native → intervention (cm) |
| --- | ---: | ---: | --- | --- |
| Tampere S3 / Pixel | 33 / 109 | 0.405 | −13.13/−5.56 → −13.13/−5.56 | +19.94/+13.24 → +20.58/+12.26 |
| Tampere S3 / OnePlus | 33 / 109 | 0.374 | −0.76/−0.76 → −0.76/−0.76 | +20.83/+16.94 → +20.54/+18.07 |
| Tampere S4 / Pixel | 13 / 47 | 0.322 | 0.00/0.00 → 0.00/0.00 | −36.47/−15.17 → −37.91/−13.16 |
| Tampere S4 / OnePlus | 13 / 47 | 0.656 | −5.77/0.00 → −5.77/−3.85 | −7.65/−4.54 → −8.76/−5.75 |
| ULISS S2 | 26 / 73 | 0.233 | −3.85/0.00 → −3.85/0.00 | +2.80/+1.28 → +2.77/+1.39 |

Unlike the absolute differences in the table, the *signed* earlier
minus later feature differences were close to zero on S3 (+0.006/+0.017
m/s²) and on ULISS (−0.005 m/s²), but negative on S4 (−0.118/−0.317
m/s²). There is no universal direction of restored signal strength.
Replacing the restored values shifted the predicted center by roughly
1.4–6.2 cm in mean absolute terms across the ten cohort/device-by-sign
cells. Yet nine of ten raw coverage contrasts, all adjusted coverage
contrasts, and **all ten MAE signs** survived. The S4 OnePlus later
raw coverage became worse while its MAE still favored synchronization:
an isolated coverage drop does not establish the joint hypothesis.

**Decision.** Equal counts are not equal feature contents, but under
this particular value replacement, the newly restored values alone did
not account for the observed walk-to-walk reversal. The test leaves
unchanged the temporal positions of the remaining input, B that drops
out of each shifted arm, and the phone-based chord frame. It therefore
does not show that only the mask matters. It also does not establish how
informative acceleration features are about physical location. To
distinguish what the shift *reveals* from what it *removes*, the next
diagnostic must operate on both sides of the B exchange and preserve
the same model and A and scoring coordinates. A separate Shanghai
route-based stress test remains geometry-driven, not field scoring.

## Reproduction

Follow the hash-checked [F11 Tampere download](pmsd_tampere_shared_support.md),
[F12 weight recipe](pmsd_tampere_frozen_neural.md), and [ULISS release/extraction
commands](round17_uliss_external.md). Then:

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_exchanged_inertial_signal \
  --tampere ../tampere --frozen ../frozen --uliss ../uliss \
  --uliss-archive ../uliss.7z --uliss-readme ../uliss-readme.txt \
  --out results/pmsd_exchanged_inertial_signal.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

The full suite passed 82 tests. Only grouped numeric summaries and
scripts are published, not raw traces or fitted weights. No field or
S9 scores are claimed.

[Aggregate observations and scores](../results/pmsd_exchanged_inertial_signal.json) ·
[Reproduction script](../scripts/pmsd_exchanged_inertial_signal.py) ·
[Findings ledger](FINDINGS.md).
