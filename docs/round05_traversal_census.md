# Round 05: Tampere traversal census

## Question and protocol

Can the full pedestrian portion of the [Hervanta release](https://doi.org/10.5281/zenodo.8340005) support a genuinely independent three-way split, and does the Round 04 equal-budget construction work outside a single recording?

The archive is CC BY 4.0; see Grenier et al., [companion paper](https://doi.org/10.3390/electronics12234781), sections 4.1–4.3 and Table 3. Scope is all 15 dynamic logs in S2/S3/S4, and all six corresponding backpack rover reference files. Static logs were excluded by design. Range downloads were bounded to 155 MiB compressed; each extracted ZIP member was checked against its ZIP CRC, and its SHA-256 recorded. Raw traces and positions are not redistributed.

Unchanged from Round 04: time-only pairing among same-scenario/date references using declared GPST with a fixed 18-second subtraction; no offset chosen by position agreement or eligibility. UTC is anchored to the median difference between GPS fixes' UTC and elapsed-realtime clocks. Primary accelerometer timestamps use elapsed realtime; logged UTC and ±50 ms perturbations are secondary diagnostics. The ±50 ms probes are not validated uncertainty bounds. Use nonoverlapping 24-second windows, 1-second grid, 10-cell centered block, first 30 seconds excluded, 1.25-second maximum bracket width for reference and 2 m minimum chord. The reference enters eligibility and alignment diagnostics only; no model receives reference samples or is fitted in this round.

Unit of evidence: S2 Pixel 7 and Pixel Watch were recorded simultaneously; other S2 devices were recorded on separate traversals. S3 and S4 devices share one physical traversal per scenario. We count an accepted scenario/date/reference combination once, and do not treat separate traversals, device streams or windows as separate people.

## Reproduction

From repository root, Python 3 and NumPy:

```bash
python -m unittest discover -s tests -v
python -m scripts.tampere_cohort --raw ../raw/round05 --out results/round05_tampere_cohort.json --download
```

After verified extraction, omit `--download` to rescore locally. The machine-readable report preserves observed exclusions, reference comparison, clock residuals, perturbation membership changes and mask denominators for each stream.

## Measured result

| Scenario | Logs attempted | Aligned usable streams | Physical traversals | Attempted device-windows | Exact matched offsets | Both signs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S2 campus/urban canyon | 5 | 5 | 4 | 109 | 77 | 74 |
| S3 suburban | 5 | 4 | 1 | 405 | 321 | 289 |
| S4 forest/lake | 5 | 5 | 1 | 309 | 245 | 228 |
| Total | 15 | 14 | 6 | 823 | 643 | 591 |

- The S3 watch lacked enough usable input; the companion table independently indicates no inertial stream for this recording. The other 14 logs had a uniquely time-matched rover reference under the fixed rule. All six traversals yielded eligible windows, but took place on just **two dates** and lack a verified participant split. The 643 are **device-windows**; some share the same physical motion. Neither these windows nor the six traversals can furnish three date-disjoint groups in this dataset.
- Rejected across the 823 attempted windows: 56 reference brackets unavailable, 101 short chords, 20 with no exact positive exchange and 3 with a naturally missing target observation. Counts add up to 823 with the 643 eligible windows.
- Substituting the logged ACC UTC column changed support membership in **13/14** streams: 18 device-windows gained and 22 lost. A ±50 ms perturbation changed membership in 8 streams (−50 ms) and 9 streams (+50 ms), respectively. The median absolute log-versus-event offset ranged from 47 ms to 18.41 s between streams; some recordings were near the GPS–UTC difference in magnitude, but this audit does not identify the cause. The worst max absolute GPS anchor residual was 498 ms, so timestamp qualification at sub-second scale still matters.
- 21 named archive members were CRC-verified after downloading 152,802,105 archive bytes, not the full archive. The JSON is aggregate-only apart from the original publication's filenames and content identifiers. Ten regression tests passed. This round neither estimates predictive coverage nor measures any metro passengers.
