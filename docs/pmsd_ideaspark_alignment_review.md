# Alignment review: from calibration diagnostics back to IdeaSpark

Re-read the English IdeaSpark card, its English technical account, the
processed-data program and the findings ledger through F23/D06.

| IdeaSpark requirement | Evidence so far | Scope decision |
| --- | --- | --- |
| Same hidden position and endpoints; move one contiguous B gap with equal raw/occupied-cell budgets | Achieved in supported native windows and deliberately constructed mechanism tests. | Preserve this intervention; compare earlier and later separately. Do not replace it with an unmatched dropout sweep. |
| Coverage against nominal, point error and proportional width response | Native pilots are descriptive. F18–F23 expose distinct coverage, error and calibration behavior. | Use the three joint quantities and signed contrasts when evaluating models. Proper interval score is additional, not a substitute. |
| Frozen source-fitted quantile Transformer and BiGRU on a held-out domain | F09 is a small MLP; F18–F23 are controlled witnesses and linear estimators. F20–F23 fit on labelled target subsets. | Few-label adaptation is a secondary question, not the frozen source-only test. Return to the source-only sequence architectures rather than extend the allocation grid. |
| Demonstrate a real mandatory outdoor transfer and the occurrence of natural synchronized loss | Station media currently identify routes and some playback events. They do not identify same-run native observations, reference position and listener liveness. | Route evidence supports corridor choices and identified media annotations. Neither synthetic nor ordinary-walking scores are transfer or natural-loss measurements. |

## Empirical support for the F23 follow-up

Use the exact archived symmetric-mask windows of F09. Source fit was
28 Vienna windows across three rig records. ULISS S1 supplies 2 and 7
windows in two passes for adaptation; ULISS S2 supplies 26 windows in
three held-out passes (7, 7, 12). Those are two people, not 35 independent
subjects. The S1 adaptation supply is **nine**; even optimistically
counting windows as independent, allocating 25%, 50% or 75% to fitting
leaves 7, 5 or 3, all below the minimum nine for F23's finite ordinary
90% split-conformal rank. The prior F09 weighted empirical pad is a
different rule and remains a valid descriptive calculation. It does not
confer an exchangeability guarantee. Tampere provides 33 and 13 common
windows in two physical walks on one date, with two co-carried phones.
It cannot turn those nine calibration windows into a larger set of
independent ULISS calibration participants. Do not multiply by number
of offsets, swap walkers across easy splits, or relax the requested
coverage level to manufacture a replica. No native allocations were
scored in this round; the native scores already in the ledger remain.

```sh
python -m scripts.pmsd_native_allocation_support
```

The comparisons are reviewed at the start and end of each research
round. A useful entry states the IdeaSpark question it addresses, the
invariant being held, what the evidence identifies, and the next
decision. No new periodic monitoring is implied by this review.
