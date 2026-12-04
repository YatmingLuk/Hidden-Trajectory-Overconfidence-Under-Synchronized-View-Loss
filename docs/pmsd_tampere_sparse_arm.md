# F29: the IdeaSpark S5 sparse comparator on real paired records

**Question.** The S8 reveal adds two independent measurements and checks
model sensitivity to genuinely new local evidence. The English IdeaSpark
S5 comparator asks a different question at **equal native observation
budget**: what changes when missing records are scattered instead of
removed in one synchronized block? This supplements the existing signed
continuous comparison without folding sparse outcomes into it.

## Fixed design

Use the F27 33+13 common Q=1 Tampere windows. For each walk, phone, and
window, count and unrank legal sparse pairs from pre-aggregation raw
membership. Both masks hide the midpoint cell. Outside it, selected
cells must hold a raw observation in the selected view and may belong
to no more than one mask. Match each view's exact raw row count and
occupied-cell count deleted by synchronized W, hold the original phone
endpoints and scored rover midpoint fixed, and use the existing
per-cell feature aggregation. Hash the fixed "S5-public-r1" tag, walk,
phone and grid start into the integer seed; use one uniform rank per
phone/window shared by all predictors. Report empty support and any
DP budget exhaustion separately; keep the synchronized and continuous
results intact.

Regenerate and hash-match the six full F27 model states, use the same S1
pads, and compare synchronized versus one exact sparse draw on the
sparse-supported subset. Report metrics raw and padded, split by walk
and phone, with equal window weights. These models were trained on the
continuous-arm suite: this measures their frozen response to a new
missingness pattern. It is a score conditional on the specified draw,
not a sparse-trained model comparison or an average over repeated draws.

## Observed

All 46 physical windows (92 paired device-window rows) support an
exact sparse draw. The number of legal mask pairs per device-window
ranges from 14,157,000 to 90,068,550. The counter initially received
NumPy cell arrays, which cannot be truth-tested; passing
count-preserving placeholders to the exact counter fixed that
interface without changing any budget, row membership or seed.
The resulting payloads passed the hidden-value mutation check.

On the frozen draw, sparse placement lowers median-prediction MAE
in **19 of 24** model/seed-by-panel comparisons. The most consistent
panel is S4 OnePlus: six of six improve by 7.2–32.3 cm, while its
raw coverage is unchanged. The biggest raw coverage change is S4
Pixel for one Transformer initialization, from 46.15% to 76.92%.
Ranges count repeated model fits and acquisitions on two measured
walks; these are descriptive paired scores.

After applying the identical S1 pad, sparse and synchronous coverage
match in all 24 comparisons: 100% on three panels, 87.88% on S3
OnePlus. Sparse placement has a better proper interval score on
17/24 raw comparisons and 9/24 padded comparisons. The same budget
supports meaningful differences in point error even when nominal
interval coverage is insensitive to the change in mask placement.
The above is the registered-style one-draw result; a separate
seed-sensitivity diagnostic can test which signs depend on that draw.

```sh
python -m scripts.pmsd_tampere_sparse_arm \
  --vienna ../data/vienna --tampere ../data/tampere \
  > /tmp/pmsd_tampere_sparse_arm.json
```

[Full grouped results](../results/pmsd_tampere_sparse_arm.json).
