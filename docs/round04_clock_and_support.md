# Round 04: public second-source ingest and temporal sensitivity
No model tuning, early stopping, field-data fitting, city replication, or reconstruction of actual
metro passengers. Raw third-party logs remain outside Git.

## Tampere Mimir / Hervanta, actual cross-instrument ingest
Grenier et al., [release 8340005](https://doi.org/10.5281/zenodo.8340005) (CC BY 4.0)
and [instrumentation and scenarios](https://doi.org/10.3390/electronics12234781), especially §4.1.2.
One Samsung A52 S2 urban-canyon walk. Downloaded only the README, phone log, and the two same-date
candidate NovAtel rover solutions with bounded HTTP ranges and checked ZIP-member CRC. No Wi-Fi
signals, coordinate rows or sensitive participant attributes committed. The archive member checks
and version are recorded in results/round04_tampere_extract.json.

RTKLIB reference times explicitly declare GPST; convert to UTC with the 2023 18-second correction
([USNO](https://www.cnmoc.usff.navy.mil/Our-Commands/United-States-Naval-Observatory/Precise-Time-Department/Global-Positioning-System/GPS-Timing-Data-and-Information/)).
Select the reference by predeclared time overlap; one candidate overlaps all 543 phone GPS fixes,
the other none. Of 543, 515 have a reference bracket at most 1.25 s. We did not fit a clock offset
or geospatial transform against hidden target positions. The receiver is backpack-mounted;
RTKLIB reported coordinate SD is not the full target uncertainty, and 270/678 reference rows
are float. Example 2.77 m median GPS-to-reference disagreement is a diagnostic, not reference error.

For accelerometer timing, anchor its Android elapsed time using the median offset of paired GPS
Fix UTC and elapsed-time fields (maximum absolute anchor residual 40.3 ms). The ACC record's
logged UTC column differs from this estimate by **1.287 s median absolute**. This identifies a
material difference between two timestamp fields; it is not proof of exact alignment or known
network/callback latency. This comparator is essential: it yields the same 15/21 count while
choosing two different usable windows. A ±50 ms stress perturbation yields 14–16 valid windows,
and the composition changes. The 50 ms is a sensitivity setting, not a certified error bound.
Primary event-time assignment yields **15/21** eligible continuous windows, **14/21** with both
signed directions. Do not treat 21 windows as 21 independent trials or merge them with ULISS
to train/test a field model without independent fit/certification.

## Mobile-GVIO v2 Outdoor-1, measured prefix only
A 16 MiB ZIP-prefix range extraction decoded 28 full ROS chunks, 1 valid GNSS record and 93
valid IMU records over 0.92 s; no images were stored. Prefix begins ~287 s before the independently
read reference's first time. **No overlap in this prefix:** this does not establish the remainder
is disjoint and is not an estimated clock correction. ZIP prefix does not have full-member CRC
coverage; the complete reference member was CRC-verified in round 03. A longer streamed decode,
or separately downloadable sensor-only streams, is required rather than materializing the bag.
Do not infer independent training examples from multiple slices of this sequence.

## Reproduce
```sh
python -m scripts.tampere_extract --out-dir /tmp/pmsd-tampere-raw --manifest /tmp/pmsd-tampere-member-hashes.json
python -m pmsd.tampere --source /tmp/pmsd-tampere-raw --out /tmp/pmsd-tampere-audit.json
# CRC-checked Outdoor-1 ground_truth.txt from the procedure in docs/mobile_gvio_range_audit.md:
python -m scripts.gvio_prefix_audit --mib 16 --reference /path/to/ground_truth.txt --out /tmp/pmsd-gvio-prefix.json
python -m unittest discover -s tests -v
```
