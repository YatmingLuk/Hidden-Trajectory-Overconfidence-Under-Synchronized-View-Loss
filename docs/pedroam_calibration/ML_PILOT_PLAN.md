# PMSD: Approved ML work plan

**Status:** Approved for two parallel small pilots; planned, not a results report.  
**Decision:** 2026-12-05.  
**Context:** [Original IdeaSpark alignment](../pmsd_research_alignment.md), [findings ledger](../FINDINGS.md), [F112 evidence and design checks](F112.md).

## Keep the original experiment fixed

The IdeaSpark field question remains the joint contrast on the same qualifying street-transfer trip: with endpoints, first-view mask, hidden midpoint, and per-view observation budgets matched, does synchronized view loss lower coverage, raise midpoint error, and widen intervals too little relative to the error increase? Keep both signed shifts, the existing splits, the independent time-aligned reference, and the established scoring rules. Neither pilot changes those arms, replaces the original hypothesis, or reuses a protected test trip for tuning. The two pilots may run in parallel; neither depends on the other succeeding.

## Pilot A: Conditional forecast consistency (diagnosis)

- Keep the first view, endpoints and hidden query fixed. Make a common coarse input by hiding the union of the two second-view gaps. Restore only the observations belonging to each proposed arm. Each arm is nested relative to the common coarse input; synchronized and shifted arms are not treated as nested in each other.
- With predictive means and variances, compare mean squared forecast revisions with the mean reduction in predictive variance, separately for each coarse-to-rich comparison. Also check whether rich minus coarse forecast probability averages to zero **within predefined coarse-information contexts**, at frozen CDF thresholds (or fixed events). Report signed context-level results alongside pooled summaries so equal and opposite errors cannot cancel. Existing three-quantile heads do not provide moments or a full CDF by themselves.
- Start with source-only, exact-oracle controls: a well-specified case, a skewed case, and a deliberately inconsistent case whose positive and negative residuals cancel when pooled. Compare contextual and pooled diagnostics. A positive-control failure prompts a design or implementation check; a successful diagnostic characterizes forecast consistency, while held-out reference scores separately evaluate accuracy and coverage.

## Pilot B: Retained-observation reliability (prediction)

- Fix the predictive center initially. Fit interval scale using only information available without the hidden target: the quality of retained location observations and their temporal distances to the hidden query. Use the same eligible retained observations and scoring frames in each comparison; never use the hidden midpoint position, its reference, or the sync/shift label as a scale feature.
- Compare with a plain probabilistic smoother and conventional adaptive calibration, including a same-center calibration comparison to isolate the contribution of scale. Keep source fit/calibration and evaluation disjoint by complete physical walk, respecting participant/date blocks where required. Use source-only controlled cases that vary observation quality holding timestamps/counts fixed and vary gap geometry separately. Freeze features, thresholds, baselines, and the definition of difficult cases before opening a new holdout.
- Report the proper interval score, nominal coverage, width, and center error on the same paired windows, aggregated by whole walk. Record uncertainty and difficult-group coverage separately. Advance as a paper method only if **new, complete held-out walks** show better interval scores against the baselines without a material difficult-group coverage cost. Prespecify the materiality rule on source data before evaluation. Otherwise record the result and keep it distinct from Pilot A.

## Execution order and evidence boundaries

1. Implement the small source-only checks for both pilots; report each outcome separately. Leave existing field, calibration, and test assignments intact.
2. Use an eligible new full walk only after the data and split are checked and both protocols are frozen. Label synthetic, real non-transfer and qualifying street-transfer evidence separately. A street-transfer result still requires evidence from that physical transfer.
3. Add measured results and reproduction commands to the findings chain as they become available. Keep this approval record separate from those findings. The OpenAI reviews informed the validation design; the Fable consultation motivated the nested diagnostic; the reliability predictor is a separate project proposal. No raw logs or private API transcripts are part of this record.
