# N3: connect the frozen score path to both learned predictors

This constructed integration test is not a field hypothesis test. Keep
Round 02 artifacts and generator semantics intact; use the same analytic
excursion, sensor signal/noise, train/calibration/evaluation generator
seeds (111/222/333), 240/80/120 trip counts, three parameter seeds
(11/29/47), original architectures, 12 epochs, optimizer, batch size and
inference settings. Keep the original fully populated fixture as a
pinned replay and check its archived arm summaries; the new fit is a
separate mixed-sign-support challenge, not a replacement of old numbers.

* Intervene on raw auxiliary multiplicity deterministically by trip index,
  independently of truth: on index modulo 4 equal to 0 (1), append an
  exact-copy raw sample at the first (last) centered-mask cell. Keep all
  admissible shifts according to raw/occupied-cell budgets, do not drop
  one sign posthoc. The other two residues retain both signs. This is a
  coverage-of-code challenge about exact weights, not a sensor assumption.
* Freeze one equal-trip-side calibration adjustment per fitted predictor,
  with old equal-trip only as a sensitivity on the same fitted outputs.
  Adding a side cannot reweight offsets within a side. Both models see
  identical training examples and math; their parameter counts are not
  identical, so emphasize within-model paired comparisons, not ranking.
* Fit the two documented endpoints controls, KNN k=15 fixed without
  selection and training-only scaling, and linear interpolation intervals
  from one residual per calibration trip. Compare exact endpoint invariance.
  Scope of all controls and all groups is synthetic.
* Register one 48-interval reporting family within each **separate fixed
  seed/world stress**: both models by two offset sides, twelve metrics
  per cell; controls not included in inferential family. Use 30 constructed
  day blocks of 4 independent trips (not actual sampled days), 20,000
  shared bootstrap draws, family gamma .05, alpha .10, min 10 supporting
  constructed blocks, at least 5 expected draws per tail, illustrative
  epsilon_C=0.10, epsilon_E=0.05 m, width and error floors 0.10 and
  0.05 m. Apply exact S9 rule without selecting training runs or labels.
  This is a mechanics test, not a cross-seed/world confidence family.
* Evaluate reference reveal in a separate namespace. Reference flanks are
  generated from the world with independently seeded 0.02 m position
  noise; neither calibration nor fitting consumes them. Baseline and
  insertion share the scoring target, and no q reference enters either.
  Report median point error change and exact number of qualified trips.
  Do not assume the fixed predictor can interpret this unfamiliar mask.
