# F23: robustness on fresh synthetic draws

F22 found that a train-heavy target label split can slightly lower average proper interval score while making uncertainty less reliable in the worst arm. Test that trade-off without reusing the exploration draws. Keep the F22 candidate set and lambda = 32 fixed. Run two new seeds (each regenerates the source fit and target/test cohorts) at three target coupling magnitudes (0.5, 1.0, 1.5 times the original), in both F20 target worlds. The source law and masking remain unchanged; recompute the world-aware oracle variance at each magnitude. Use 80 repetitions per seed–magnitude–world cell. The two worlds share observable test draws and cells are not independent evidence about real riders.

- At 256 labels, 75% versus 50% allocation to center fitting improves average proper interval score in **12/12** cells, but worsens the tenth percentile of worst-arm coverage in **12/12**, by **0.67–2.82 percentage points**. The joint screen is lower in 9 cells, equal in one and higher in two. This reproduces the score/tail trade-off, not a universally worse joint-pass rate.
- At 512 labels the 75% split again improves mean score in 12/12; the worst-arm coverage tail is worse in 11/12. At 64 labels the same 75% allocation worsens mean score in all 12 cells: calibration starvation is not compensated by extra center data in this comparison.
- Across 128, 256 and 512 labels the 50% split outperforms radius-only on average proper score in **36/36** cells. At 64 labels it wins in 11/12. No claim that it dominates width-only on coverage, or that these label counts are field sample-size requirements.

The target coupling and mask setup remain constructed. Variation over repeated target samples and test cohorts still cannot replace independent measured walks. The next comparison should bring the fixed candidates to already labelled native walking data where an independent calibration/test split is feasible; otherwise keep the evidence at the controlled-mechanism level. No need to relabel a metro video for this particular question. The extended allocation script reproduces the original F22 output exactly apart from the added coupling metadata at its default seed/magnitude.

```sh
node scripts/pmsd_target_allocation_robustness.mjs --compact > /tmp/pmsd_target_allocation_robustness.json
# Without --compact: all budgets and paired contrasts.
```
