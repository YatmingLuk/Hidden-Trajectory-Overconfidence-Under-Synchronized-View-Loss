# F19 exploratory: by-mask calibration can fail under hidden coupling shift

This small CPU pilot extends [F18](pmsd_target_coupling_witness.md) to an
estimated predictor before any larger neural fit. Standard-normal
position-side summary and B cells, same masks, and same hidden
coupling constructions as F18. Use 4,000 synthetic training draws
and 2,500 independent calibration draws from the later-restored-signal
world; use 20,000 fresh test observations, identical across all three
worlds. The label is identical across masking arms within each world.
Fit one OLS center per mask. Freeze three radii from separate
calibration residual sets or a single pooled 90th-percentile radius.
The pooled quantile is an empirical baseline, not a split-conformal
guarantee for a dependent stack of three residuals from the same draw.
The mask-wise estimates use one residual per draw per mask. The later
arm has learned information in the training world that is wrong in
the hidden-shift worlds. The world-aware oracle is a labelled
population benchmark, not a feasible model on unlabelled shifted inputs.

| Evaluation world (later B mask) | Pooled coverage | By-mask coverage | World-aware oracle coverage |
| --- | ---: | ---: | ---: |
| Later shift restores signal (in-regime) | 95.15% | 89.59% | 89.88% |
| Earlier shift restores signal (same input law) | 82.17% | 73.65% | 89.99% |
| Both shifts remove signal (same input law) | 82.17% | 73.76% | 89.84% |

For the later arm the pooled interval width is 3.147 versus the by-mask
width 2.621 in normalized units; the center and its MAE are shared.
The arm-specific calibration corrects the in-regime later arm but
worsens held-out coverage when the invisible conditional law changes.
The later-arm proper score also worsens under those shifts, not just
coverage (5.053→5.675 and 5.071→5.695; lower is better). This is
a single synthetic seed, not a population estimate, a neural model
result or a finding about real metro data. Report source-conditional and
labelled target-conditional comparisons separately in the next experiment.

```sh
node scripts/pmsd_source_shift_calibration_pilot.mjs > results/pmsd_source_shift_calibration_pilot.json
```

[Metrics](../results/pmsd_source_shift_calibration_pilot.json) ·
[Script](../scripts/pmsd_source_shift_calibration_pilot.mjs) ·
[Proposed reuse plan](pmsd_processed_data_program.md).
