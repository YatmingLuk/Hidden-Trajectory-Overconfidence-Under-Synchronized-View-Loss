# DWR1: continuous wheel-reference eligibility and timing audit

Secondary endpoint only: cumulative along-path distance at the center of a
24 s window, never a 2D position or a metro transfer. Source frozen to Dryad
version 325529, the same hashes as the observation-gap audit. No fit,
normalization, or calibration involving the wheel labels.

1. Census all continuous reference designations. Require readable,
   finite, strictly ordered time and strictly increasing distance with 1 m
   increments for strict technical eligibility. Keep file/metadata status
   separate. Reference times use the documented signal-start clock.
2. Screen concerted/shared reference acquisitions across the entire
   continuous cohort, not only inputs with both sensors. Compare identical
   sequences and near copies after constant time/distance rebasing; a match
   must have at least 20 events, at least 90% of each trace, and at most 50 ms
   maximum residual over their common segment. Record matched components in
   aggregate. This screen can find reuses, not prove ownership for otherwise
   unmatched tracks. Strict participant-specific scoring requires documented
   individual wheel acquisition or an equivalent original provenance record
   and clock evidence beyond column names. Generic methods descriptions,
   absence of duplicates, plausible event bounds, and inferred shifts are
   not substitutes. If the provenance/clock gate fails, report only counts
   and timing bounds, with no scored model or effect estimate.
3. Reuse the prior app-specific sensor timestamp admissibility checks. Use
   the same fixed disjoint windows, one-second cells, q=12, centered length
   10, location always masked with the centered block; positive acceleration
   exchanges require equal counts of raw admitted rows and occupied cells.
   This is a controlled-mask support check, not a test on natural gaps.
   At q require both modalities originally present; count windows with
   earlier, later, or both signed offset choices.
4. Independently require the wheel bracketing events at start, q, and end
   to lie within 1.5 s either side (strictly before/after unless exact).
   The observed neighboring distances bracket cumulative distance under
   monotonicity; do not pretend that a 1 m event is continuous truth.
   Recompute at -1 and +1 s clock shifts, separately and their intersection;
   report midpoint and center-minus-start bracket widths, not point errors.
   Also report overall perfect-clock reference availability without any
   equal-budget selection. Keep person counts and release no track-level
   identifiers, file names, times, positions, or reference values.
