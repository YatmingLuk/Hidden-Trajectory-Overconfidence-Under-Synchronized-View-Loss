# Dual-sign reanalysis on the same real observation windows

## Decision being isolated

Earlier and later inertial-mask shifts can be feasible on different windows.
To distinguish the sign of the shift from that difference in membership,
replay R16–R18 and keep only windows supporting both directions. Each
retained window uses one synchronized prediction, one location mask, one
fixed hidden time and exactly the same independent reference in both
comparisons. Use the archived per-direction set of exact-budget offsets:
mean within direction and window, then within participant (or Vienna rig),
then equal weight across those groups. We do not force the same absolute
shift distance in both directions; this estimates the difference between
the two supported offset pools, not an isolated effect at fixed magnitude.
R17 and R18 remain separate because one person appears in both. No new
window, model fit, clock alignment, or field trip is added.

## Nominal reference: differences are synchronized minus shifted

| Archived cohort | Identical windows in both columns | Earlier: coverage Δ (pp) | Later: coverage Δ (pp) | Earlier / later absolute-error Δ (m) | Earlier / later width/error cross-product (m²) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [R16 Vienna](round16_vienna_real_scores.md) | 28 | +39.32 | +18.90 | −1.079 / −0.653 | +3.959 / +2.446 |
| [R17 ULISS static start](round17_uliss_external.md) | 12 | −11.11 | +12.50 | −0.090 / −0.752 | +0.293 / +2.820 |
| [R18 ULISS moving start](round18_uliss_moving_results.md) | 23 | −2.08 | +20.69 | −0.265 / −0.126 | +0.894 / +0.476 |

The ULISS coverage reversal survives the common-window restriction:
earlier and later contrasts differ by 23.61 pp in R17 and 22.78 pp in R18.
Thus **window membership cannot explain that reversal**. This does not
distinguish pure shift direction from other differences in the supported
offsets. At the nominal reference, none of the six cohort-by-direction
comparisons shows all three predicted directions: where synchronized
coverage is lower, absolute error is also lower. The sign convention for
the cross-product is the same as S9:
`width_sync × error_shifted − width_shifted × error_sync`.
A negative value means width grows less proportionally than error
when both denominators are positive. All absolute coverage and proper
interval scores are in the machine-readable file.

On the **same** time-stable windows (27, 12 and 23 respectively), changing
only the reference clock labels by +1 s produces the predicted raw sign
combination in the earlier ULISS comparisons (both R17 and R18); −1 s
does so for the later Vienna comparison. E.g., R18 earlier goes from
−2.08 pp and −0.265 m to −16.07 pp and +0.078 m under the +1 s
label perturbation. Neither setting estimates the real clock error; neither
can be picked as a favorable result. This is a clock-sensitivity diagnostic
for the fixed Gaussian heuristic, not a confidence interval, a calibrated
neural result, an S9 inference, or a result on passenger transfers. No
metro field evidence has been added.

## Reproduction

Pinned inputs: Git parent `7319f87770f51404135a9b55b428bc1c51dc4aac` for
the original scoring code and archived results; follow the R16 `--download`
and R17 download/extraction commands. The replay reproduced all three
prior JSON outputs byte for byte. The new script checks both ULISS source
SHA-256s and the Vienna extracted members against the archived manifest,
checks all expected dual-sign counts, and asserts that the two comparators
share the same synchronous scores in every retained window. No raw sensor
data or per-window timestamps are exported.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.matched_real_score \
  --uliss /tmp/pmsd-current/uliss --archive /tmp/pmsd-current/uliss.7z \
  --readme /tmp/pmsd-current/uliss-readme.txt --vienna /tmp/pmsd-current/vienna \
  --out results/pmsd_dual_sign_real_scores.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -q
```

[Aggregate results](../results/pmsd_dual_sign_real_scores.json) ·
[Reproduction script](../scripts/matched_real_score.py)

## Follow-up: match the absolute shift in both directions

The analysis above controls the window membership but not the distribution
of shift magnitudes. On the same raw recordings, require a symmetric pair
`(-k,+k)` for each retained magnitude. Both members must independently
satisfy the existing budget and hidden-target rules. Compare this with
using all valid offsets on those same windows. All 63 cohort-windows
remain; the six nominal coverage contrasts still have the same signs.

| Cohort | Both signed offsets retained | Earlier coverage Δ (pp) | Later coverage Δ (pp) | Earlier / later absolute-error Δ (m) |
| --- | ---: | ---: | ---: | ---: |
| Vienna R16 | 198 of 236 | +39.32 | +12.73 | −1.027 / −0.381 |
| ULISS R17 | 60 of 85 | −9.72 | +12.50 | −0.193 / −0.560 |
| ULISS R18 | 114 of 162 | −2.98 | +13.23 | −0.187 / −0.242 |

These are individual offsets, not independent observations. The ULISS
coverage reversals are not explained by different eligible windows or
different absolute shifts; the later-side magnitude changes when unmatched
offsets are removed. Neither cohort shows higher error alongside lower
coverage at the nominal label after this control. The interpretation
remains specific to the fixed heuristic and the observations exposed on
each side; it is not an inference on trained neural models or transfers.

Re-run with `--mirror-mode support` (all valid offsets on windows that
admit at least one symmetric pair) and `--mirror-mode exact` (only
symmetric pairs). The default replay is byte-identical to the table
already published, and the full 68-test suite passes.

[Equal-magnitude JSON](../results/pmsd_mirrored_real_scores.json).
