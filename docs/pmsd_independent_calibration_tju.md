# F34: independent-calibration candidate with real pedestrian RTK

**Alignment.** The IdeaSpark S5/S6 calibration panel needs supported
paired windows, original raw-record and occupied-cell deletion counts,
and independent midpoint truth. F33 traced the current 9.54–10.50 m
pads to a single S1 pass. Keep ULISS S1 TEST_03 in calibration; keep S2
and both Tampere test walks unchanged. The question is whether new
records can add genuinely separate calibration walks, not additional
windows from the same person.

## Author archive and grouping

The [Tianjin University author release](https://github.com/WirelessGroupTJU/TJU_IMU_DS/tree/master)
documents natural outdoor campus walking, handset accelerometer and
1 Hz phone GNSS, and a separate RTKLite receiver. The linked
[public Google Drive preview](https://drive.google.com/file/d/1sFQ2tn3P3tF2SfuA1Vkcy_ofJf8QZw3c/view)
identifies `TJU_IMU_DS.zip`. Its ordinary public download form returns
HTTP 206. ZIP directory enumeration finds a 4,095,161,822-byte
archive with 208 H5 files, 208 sidecars and two split manifests.
No original companion Android or rover logger files appear in the
archive directory. The [author mirror](https://github.com/WirelessGroupTJU/PoseFreeTrack)
returned HTTP 403 from this cloud path; the public Drive route worked.
No raw data or participant labels are redistributed.

The split manifests have 156 and 52 rows and ten participant tags
in total; all ten recur across the author's two splits. An external
calibration cohort could use the archived participant tags and
recording dates to form its own distinct blocks, rather than inherit
those splits. Eight archive files were chosen by minimum compressed
member size within each of eight fixed device/date folders over all
six phone models, in two panels. Their sidecars indicate six distinct
nonempty participant tags and one missing tag, with repeated tags
deduplicated. The inputs are a feasibility sample, not a random sample
of all 208 H5 files. The sample fetched about 156 MB of named compressed
members rather than the complete archive.

## Outcome: provenance, not access, is the material gate

All eight H5 files have acc, phone fix and rover GGA on a shared
10 ms grid. Numeric H5 arrays were read with h5py; the string-only
Source payload was inspected using pickle opcode inspection, with no
object unpickling or executable download. The phone and rover tags
identify original rows preserved on that grid, but each sampled
accelerometer file has only **0–3 Sensor-tagged rows**; other rows are
labelled `Inter`. The GGA quality field also has noninteger
interpolated entries in some files, which were never interpreted as
real receiver states.

Use only Sensor-tagged A/B rows and Q=4 Sensor-tagged rover
brackets, with the archived 24 s / 1 s grid, endpoint and midpoint
gates and exact signed B-mask budgets. On 123 candidate windows:
101 lack an originally present scoring-cell observation in at least
one view after earlier reference/endpoint checks, 16 lack the
qualified reference, 4 lack qualifying endpoints, and the last 2
have no matched positive exchange. The sampled files therefore add
**0 native paired calibration windows**. That is a result about the
eight inspected H5s. The archive remains a promising real-acquisition
lead if a public companion source exposes pre-interpolation sensor
events or an author-provided auditable mapping to them. A separately
named processed-grid benchmark would require a mask-safe history
construction; do not treat resampled rows as the native budget.

The current S1 pads, training, and S2/Tampere test roles are untouched.
No calibration or held-out model score was recomputed.

## Reproduction

Take the normal linked Drive download route, save the resulting HTTPS
download request as `tju.url` in a private working folder, and save
the suffix response `Range: bytes=-262144` as `tju.tail`. Check
HTTP 206 and the above archive length. Then run from this repository:

```sh
python -m scripts.pmsd_tju_range_sample --work /path/to/work --panel first
python -m scripts.pmsd_tju_range_sample --work /path/to/work --panel expansion
HDF5_PLUGIN_PATH='' python -m scripts.pmsd_tju_calibration_admission \
  --root /path/to/work/extract/TJU_IMU_DS
```

[Safe aggregate audit, member hashes and denominators](../results/pmsd_tju_calibration_admission.json).
