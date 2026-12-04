# N3 results: two learned models through the formal PMSD scoring chain

**Completed on cloud CPU.** This is a constructed integration experiment,
not an empirical metro, real-sensor or transfer claim. The [frozen protocol](pmsd_neural_chain_protocol.md) was applied with no seed or sign selection.
The Round 02 complete-sign archive (23,760 rows, 36 reports) independently
reproduced its archived summaries verbatim; it was not altered.

The mixed-support challenge yielded 60/60/120 earlier-only, later-only and
both-sign training trips, 20/20/40 calibration trips, and 30/30/60 evaluation
trips. Each sign therefore uses 90 evaluation trips in 30 constructed blocks.
Both endpoint controls gave identical per-trip prediction tuples across
arms; paired aggregate differences were below numerical tolerance.
The frozen trip-side correction differs from the old equal-trip correction
in 5/12 fitted model × seed × world runs. The exact and legacy outputs are
both preserved.

## What the joint criterion distinguished

Ranges are over all three training seeds and two signs per model/world,
not separate external replications. Deltas are synchronized minus shifted.

| World | Model | Coverage delta (pp) | Median-prediction absolute error delta (m) | S9 for the six fixture cells |
|---|---|---:|---:|---|
| Informative | Transformer | -14.44 to -0.89 | +1.780 to +2.466 | 2 rule out the declared coverage drop; 4 inconclusive |
| Informative | biGRU | 0.00 to +3.06 | +0.011 to +0.056 | 6 rule out the declared coverage drop |
| Null | Transformer | -1.94 to 0.00 | -0.002 to +0.002 | 6 rule out the declared coverage drop |
| Null | biGRU | -10.00 to 0.00 | approximately -0.001 to +0.002 | 4 rule out the declared coverage drop; 2 inconclusive |

No cell supports the **joint** pattern under the predeclared bounds.
The informative Transformer increased its absolute error in both shift
directions at all three seeds, but its intervals also widened by about
0.92–2.77 m. A negative width/error cross-product alone does not establish
undercoverage. In a null biGRU cell, the observed coverage difference
reached -10 points even though absolute error scarcely moved. This is
why neither raw coverage change nor point error alone is sufficient.
The 48-interval day-block family is separate per seed/world and its
inputs are synthetic; these are not confidence statements about field
days or an across-seed claim.

## Independent flank insertion (separate diagnostic)

The reference reveal passed 120/120 constructed evaluation trips per model
fit. Point MAE decreased for all 12 fits, with decreases of 0.47–3.46 m.
The results include improved-trip counts, median paired change and baseline
MAE; the reveal was not used in training, calibration, mask selection, or
main scoring. This proves the exercised fitted models responded to the
added synthetic reference information, not that a field reference or a
replication site has been validated. The exact sparse arm was supported
on all 120 trips in each fit and is reported descriptively apart from the
paired family.

## Reproduction

Torch 2.7.1+cpu, three CPU threads, no private data, no API or accelerator.
62 tests passed. Two complete fresh deterministic runs took about 28 s
and 25 s, and the evidence JSON matched byte-for-byte.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 python -m pmsd.neural_chain \
  --legacy results/round02_synthetic --out /tmp/pmsd-n3.json
cmp /tmp/pmsd-n3.json results/pmsd_neural_chain.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests
```

Result SHA-256: `c828b0d66fc1b34bf79b556b16d6ccf03ff8902b2e0ed62ec0ac1092b894df13`.
The next research-valued check is independently measured, complementary
views on a real benchmark with valid grouping, not expanding this fixture.
