# F11: same-carrier device support in the archived Tampere data

F10 exposed a coverage ceiling in the first real-record neural pilot.
Rather than choose a smaller pad on ULISS, this step asks whether a
second held-out physical source can challenge the frozen model and old
pads. From the [existing R05 archive](round05_traversal_census.md), use
the Pixel 7 and OnePlus Nord 2 for S3 (Hervanta) and S4 (lake). Sections
4.1–4.2 of the [source paper](https://doi.org/10.3390/electronics12234781)
identify simultaneous collection with phones in separate backpack
pockets for these two scenarios. They are two physical walks on the same
date, not four people or four independent runs. Do not compare S2
handheld passes as though they were simultaneously observed.

## Matched support and target coordinates

Freeze GPST−18 s and the archived phone event-clock anchor; no spatial
clock fitting and no selection by model score. Use one nonoverlapping
24 s, 1 Hz time grid anchored to the rover's first whole second after
startup. Cross-device comparisons require the same time window and exact
signed offsets with matching |k| on both devices; each offset meets
that device's own raw-row and occupied-cell budgets. Each device supplies
its own two phone fixes within 0.55 s of the common endpoints, and its own
non-short phone chord (at least 2 m). Unlike R05, no rover-derived endpoint
is fed to the model or used to rescue an unavailable phone fix. The
rover supplies only the physical midpoint; at most 1.25 s separates its
interpolation brackets. Report the Q=1 fixed-reference subset separately
from all bracket-qualified windows. Q=1 is a release-specific sensitivity
tier, not a universal proof of positional accuracy.

## Result

| Walk | Shared grid attempts | Exact mirrored support on both phones | Q=1 midpoint subset | Q=1 common signed offsets |
| --- | ---: | ---: | ---: | ---: |
| S3 | 100 | 82 | 33 | 218 |
| S4 | 67 | 48 | 13 | 94 |

The six selected public members matched the archived R05 hashes;
62,799,148 compressed archive bytes were fetched by range. Across
the 130 common windows, 2,040 layouts (two devices, sync plus their
common signed offsets) passed the raw hidden-value mutation check.
Each within-phone comparison has identical A inputs and endpoints.
However, the target is a projection into each phone's own chord frame.
On the broader supported set, median differences in the projected
midpoint **residual** of the same physical rover point were 5.15 m
(S3) and 3.34 m (S4); median chord-angle differences were 4.16°
and 2.65°. These are differences between evaluation coordinates, not
estimates of rover error. Device comparisons conflate sensor acquisition,
mounting, and the phone-derived frames. Therefore use within-device
contrasts, compare them on common windows, and do not pool the
two devices as replications or interpret the contrast as hardware alone.

## Frozen successor: F12 (specified before any model scoring)

On both walks, score all and only the 46 common Q=1 windows with the
312 common signed offsets. Use the F09 model/control weights
regenerated from Vienna and require byte-identical weight SHA-256;
reuse the original S1 pads with matching SHA-256. Neither Tampere
nor S2 may change a pad or weights. For each walk and each phone, report
the raw and adjusted signed coverage, width, MAE, and interval scores
for full, mask-only and A-only; keep the same weights and reference.
Within-device paired differences come first. Compare their direction
across phones descriptively, without pooling or formal inference.
The release adds a physical observation domain, not a qualifying metro
transfer, not a new calibration set and not evidence of multiple
independent people. Report all cells without selecting a device.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_tampere_shared_support \
  --raw ../tampere --out results/pmsd_tampere_shared_support.json --download
```

[Aggregate support and source manifest](../results/pmsd_tampere_shared_support.json) ·
[Script](../scripts/pmsd_tampere_shared_support.py) · [Findings ledger](FINDINGS.md)
