# N2: separate the reference export offset from the phone clock gate

**Reference clock direction is corroborated; the phone streams do not qualify.**
This is an ordinary open-sky one-walker data-admission check for S2–S3,
not an evaluation of any model or a street-transfer cohort. The
[original N1 failure](nantes_ppk_admission_results.md) is unchanged.

- All 14,581 GPX labels land exactly on raw rover RINEX GPS epochs.
  The unconverted GGA time-of-day interpreted as GPS lands on 14,202;
  epoch membership alone would not distinguish the mappings inside
  the shared time span.
- The two exports agree at every epoch after the fixed documented 18 s
  GPS–UTC conversion. A second check uses original CRC-valid receiver
  BESTPOS packets and their own GPS week/time-of-week fields. In four
  logs with 619–694 overlapping position packets, the median positional
  disagreement with the postprocessed export is **0.84–1.28 m** using
  GGA UTC versus **25.70–26.33 m** using the unconverted GPX label as
  UTC. Two shorter logs did not discriminate. This evaluation does not
  use any phone position, model output, fitted shift, or hidden target.
  No explicit exported-clock setting or valid separate receiver TIME
  packet was found in the selected records.
- **0/4** phone recordings pass the separate native clock screen.
  Across 654–679 unique hardware epochs per recording, the p95
  discrepancy between UTC derived from the phone's raw GNSS clock and
  the app's recorded UTC is **10.43–10.45 s** (frozen cap: 1 s).
  The cause has not been established. We do not tune that discrepancy
  away. No paired windows are admitted and no model is scored.
- This does not make Nantes useful for S7/S8 main inference: one
  walker, no qualifying transfer boundaries, and no phone clock pass.
  Archive only as a reference/clock exclusion case; do not expand it.

Data source: [Grenier et al., Zenodo v1](https://doi.org/10.5281/zenodo.12566912),
CC BY 4.0. Read only CRC-validated range-selected members. The shared
receiver's live solution and postprocessed solution are not independent
walkers or independent GNSS position truth; the live packets provide a
separately timestamped check of the export convention. No raw trajectory
or personal data is included here.

```sh
python -m scripts.nantes_clock_fetch /path/to/private_cloud_scratch
python -m scripts.nantes_clock_followup /path/to/private_cloud_scratch /tmp/n2.json
cmp /tmp/n2.json results/nantes_clock_followup.json
python -m unittest discover -s tests
```

[Frozen gates and primary references](nantes_clock_followup_protocol.md).
