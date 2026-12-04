# F17: remove versus reveal in the same equal-budget pair

F16 held the synchronous input fixed and replaced newly visible inertial
values in the shifted input. That leaves another explanation for the
walk-to-walk reversal: differences in what each shift **removes** from
the synchronous input, rather than what it reveals. Run a paired 2×2
diagnostic: native; neutralize restored B values in shifted only;
neutralize withdrawn B values in synchronous only; neutralize both.
Use the same per-window, per-magnitude median of B values retained in
all three native arms as F16. Only the selected *present* B feature
values change. The common, unaffected B values, missing flags, fixed A,
target, reference, calibration and weights are unchanged. The edited
synchronous value stream is specific to the paired offset: do not present
it as one observed synchronous arm or as a replacement for the main
native comparison. Contrast changes add because each score is computed
separately in the two arms and then subtracted. This identity is a
readback check, not substantive evidence of no nonlinear interactions
in the predictor. The intervention does not isolate all timing or
frame effects and is not a new field experiment.

## Results

The four arms use the same 156 Tampere paired magnitudes per phone
(two walks, same date) and 73 ULISS S2 magnitudes (one participant) as
[F16](pmsd_exchanged_inertial_signal.md). The native and restored-only
F16 score vectors reproduce at (10^{-10}). Values below are raw
sync-minus-shift mean absolute error contrasts, in centimetres, with
each cell reported earlier / later. Positive means synchronization
was worse.

| Walk / device | Native | Restored B values neutralized | Removed B values neutralized | Both neutralized |
| --- | --- | --- | --- | --- |
| Tampere S3 / Pixel | +19.94 / +13.24 | +20.58 / +12.26 | +15.94 / +17.90 | +16.58 / +16.92 |
| Tampere S3 / OnePlus | +20.83 / +16.94 | +20.54 / +18.07 | +24.85 / +20.01 | +24.56 / +21.14 |
| Tampere S4 / Pixel | −36.47 / −15.17 | −37.91 / −13.16 | −34.82 / −13.56 | −36.26 / −11.55 |
| Tampere S4 / OnePlus | −7.65 / −4.54 | −8.76 / −5.75 | −12.85 / −5.18 | −13.97 / −6.39 |
| ULISS S2 | +2.80 / +1.28 | +2.77 / +1.39 | −7.17 / −0.34 | −7.20 / −0.23 |

On ULISS earlier, removing variation from the values withdrawn by the
shift flips the MAE contrast (+2.80 to −7.17 cm) while raw coverage
stays −3.85 pp. Neutralizing restored values only leaves the sign
unchanged. The ULISS later point contrast also changes sign, with a
much smaller magnitude. This rules out a simple interpretation in
which the earlier ULISS coverage and point effects rise or fall
together in this fixed-model intervention. Tampere's S3/S4 point signs
persist on both phones for both directions, even after both
interventions. Some raw coverage magnitudes move (e.g. S3 OnePlus
later, −0.76 to −2.27 pp after neutralizing withdrawn values), but
all ten adjusted coverage contrasts remain unchanged. This is not
capacity to generalize to unseen groups.

**Decision.** The information the shift removes is relevant to the
point-error mechanism on ULISS; neither side of this simple content
neutralization explains the Tampere walk reversal. Do not claim mask
geometry alone, physical information gain, or uniform overconfidence.
Instead of adding more value replacement variants to these same two
walks, the next stronger mechanism test should hold marginal sensor
noise, masks and budgets fixed and vary **how much the exchanged
content predicts the independent target** by construction. That tests a
scientific moderator rather than using raw norm-SD as a proxy for
target information. Use the real-walk results as descriptive checks
outside that controlled setting. The Shanghai route remains a separate
scenario-design anchor, not a scored case.

## Reproduction

First reproduce F16 with its archived-source and artifact checks. Then:

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_bidirectional_inertial_exchange \
  --tampere ../tampere --frozen ../frozen --uliss ../uliss \
  --uliss-archive ../uliss.7z --uliss-readme ../uliss-readme.txt \
  --out results/pmsd_bidirectional_inertial_exchange.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

84 tests passed. No sensor traces, individual outputs, fitted weights,
or field scores are published.

[Aggregate scores](../results/pmsd_bidirectional_inertial_exchange.json) ·
[Reproduction script](../scripts/pmsd_bidirectional_inertial_exchange.py) ·
[Findings ledger](FINDINGS.md).
