# One-day SHL observation availability audit (not a transfer experiment)

The [University of Sussex–Huawei Locomotion dataset preview](http://www.shl-dataset.org/download/#shldataset-preview)
was reachable and accepted byte ranges. We selected one day and one
handheld phone under the [frozen rule](shl_availability_protocol.md),
CRC-checked six members and received 1,924,668 bytes of the 2.28 GB
part-3 archive for this pilot. We do not redistribute original data.
The bundled notice describes public-domain release with attribution;
the download page says nonprofit research use only. We applied the
stricter research-only reading. Dataset credit: Gjoreski, Ciliberto,
Ordoñez Morales, Roggen, Mekki, Valentin et al.,
[IEEE Access, 2018](https://doi.org/10.1109/ACCESS.2018.2858933);
the 2023 validation note also warns about overlapping clock times for
different users, so the original day-separated preview was used.

## Measured on the released files

| Coarse activity (same one day) | Supported whole seconds | Seconds with valid position | Seconds with satellite-positive status | Seconds with any GNSS status row |
| --- | ---: | ---: | ---: | ---: |
| Subway | 11,092 | 1,543 (13.91%) | 1,647 (14.85%) | 11,092 (100%) |
| Walking | 1,049 | 1,044 (99.52%) | 1,049 (100%) | 1,049 (100%) |

Each rate has within-stream bracketing and no mixed-activity second.
Satellite-positive is not a GNSS fix; the archived file terminates
each status row with its satellite count. Counting every status row
as a valid observation would hide the absence of actual satellite
entries. The location provider is not independently distinguished in
this export. The longest observed inter-arrival within a single
subway-labeled run was 3,169.846 s for position and 1,454.898 s for
positive status (walking: 1.766 s and 1.520 s respectively). Those
are bracketing times between released records, not precisely known
outage or hardware states. Four position gaps and twelve positive
status gaps of at least 10 s were observed within subway label runs;
label boundaries may censor longer spans.

The activity labels supplied seven coarse-8 subway runs. None passed
the prespecified walk-adjacent entry or exit screen, even allowing
up to 120 seconds of stillness and/or unknown. The supplemental
tunnel annotation file contained no positive rows on this day.
The subway-vs-walk proportions are **not** a matched transfer
comparison or evidence that signal is absent along a public street.
This one day supplies no estimate of subway-to-walk transition gap
length, actual coupled sensor blackout or between-person frequency.
The authors resampled released motion to a 100 Hz grid; no documented
native inertial arrival/validity markers were established. The dense
100 Hz label grid is not motion evidence. We did not fetch the large
motion stream or use phone location as independent midpoint truth.

## Reproduce

```sh
python -m scripts.shl_selected_ranges /tmp/shl-preview-one-day
OPENBLAS_NUM_THREADS=1 python -m scripts.shl_availability \
  /tmp/shl-preview-one-day /tmp/shl_availability.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

[Aggregate counts and range-member hashes](../results/shl_preview_availability.json).
The first schema check stopped without writing results because it
treated the final satellite-count field as part of the repeated
record. The fixed parser validates the count and has a zero-satellite
regression test. No paid API or primary data collection was used.
