# Round 17: independently collected walking data, one run scored

[ULISS v2.1, Hanyuan Fu / GEOLOC, Etalab Open Licence 2.0](https://doi.org/10.57745/ZCBIIB)
provides six short real walks by two source-identified volunteers. The
archive is byte-identical to the R03 copy despite the current minor
version label. The [deposited README](https://entrepot.recherche.data.gouv.fr/api/access/datafile/163263)
confirms common GPS time-of-week and local North (x)–East (y) coordinates
for the foot reference. It does not specify a geodetic origin or explicit
units in those columns. We verified the returned archive and README
against their published MD5 and computed SHA-256. We did not download
photos. Code and aggregate outputs contain no timestamps or coordinates
from individual walks.

Separate [temporal and input preflight](../results/round17_uliss_preflight.json):
of 62 prior scan windows, 54 have a valid non-short handheld chord and
at least one exact shifted condition, 48 both signs, **before**
cross-sensor spatial alignment. Do not count those as scored. The
[scoring protocol](round17_uliss_protocol.md) set the source axis order
and candidate metric units, estimated translation from the first 20
seconds of common data and checked an independent static split and walking
split. No rotation, scale, label shift or prediction parameter was tuned.

| Run(s) | Frozen gate |
| --- | --- |
| 01 | Reference moves <0.004 m p90 in the designated motion check. |
| 02–05 | Foot-reference p95 spread in the presumed static split was about 10–15 m. The README's start-phase description cannot simply be applied from first common timestamp. |
| 06 | Pass. Static holdout separation median 0.63 m; walking holdout median 0.87 m; relative walking displacements differ by 0.52 m RMS. |

One of six recordings passed, giving 13 scored windows, 12 with both
signs, 13 with reference brackets surviving both time stresses, and 86
individual exact shifted comparisons passing input-leakage controls. No
two-person estimate: only volunteer 2 contributes.

| Matched support | Arm | Windows | Coverage | Width (m) | MAE (m) | 90% interval score (m) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Earlier B-hole shift | Synchronous | 12 | 58.33% | 3.733 | 1.532 | 8.260 |
| Earlier B-hole shift | Shifted | 12 | 69.44% | 3.762 | 1.622 | 12.367 |
| Later B-hole shift | Synchronous | 13 | 61.54% | 3.733 | 1.433 | 7.912 |
| Later B-hole shift | Shifted | 13 | 42.31% | 3.724 | 2.363 | 21.053 |

No-fit result, same predictor and equal-budget treatment as R16.
Sync-minus-shift coverage differences are −11.11 and +19.23 percentage
points respectively. The newer external result did not repeat the
Vienna earlier-shift direction at nominal labels. Under −1 / +1 s
reference labels, they become +15.28 / −11.11 and +13.59 / +29.36 points.
With a shared ±0.50 m midpoint perturbation, conservative differences
are [−22.22, +23.61] and [+5.13, +54.10] points; ±1 m includes zero in
both. These are sensitivity ranges, not measurement or statistical
confidence intervals. For the earlier offset, lower coverage coexists
with better MAE and interval score; these metrics are not interchangeable.

The foot target is not a co-located handheld trajectory. The source is
neither a documented passenger transfer nor a second independent
participant-level estimate. The four moving-at-overlap failures do not
by themselves disprove the underlying axis geometry. None were scored or
silently switched to a new alignment rule. A separate fixed early
moving-overlap translation and holdout check could test those four
failures without touching target windows; it would remain a secondary
protocol and would not certify handset/foot equivalence or a metro claim.
No paid API was used.

```sh
curl --fail --location --max-filesize 28000000 \
  https://entrepot.recherche.data.gouv.fr/api/access/datafile/163262 -o /tmp/uliss-v2.7z
curl --fail --location --max-filesize 12000 \
  https://entrepot.recherche.data.gouv.fr/api/access/datafile/163263 -o /tmp/uliss_README.txt
python scripts/extract_uliss.py /tmp/uliss-v2.7z /tmp/uliss-v2-checked
OPENBLAS_NUM_THREADS=1 python -m scripts.uliss_external_score \
  --root /tmp/uliss-v2-checked --archive /tmp/uliss-v2.7z \
  --readme /tmp/uliss_README.txt --out /tmp/round17_uliss_external_score.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

[All aggregate diagnostics and both time stresses](../results/round17_uliss_external_score.json).
33 tests passed.
