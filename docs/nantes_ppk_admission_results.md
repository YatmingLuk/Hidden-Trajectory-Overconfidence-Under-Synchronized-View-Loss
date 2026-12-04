# N1 results: Nantes open-sky phone/NovAtel reference

**Original gate: blocked at cross-export timestamp consistency.** This
audits the separately worn NovAtel reference in S1, not the [earlier S4
AWINDA reference](round06_reference_and_kuramae.md). It is ordinary
open-sky walking, not a mandatory street-level transfer or evidence of a
population model effect.

Source: Grenier et al., [Zenodo record 12566912 v1](https://doi.org/10.5281/zenodo.12566912),
CC BY 4.0, archive 5,596,780,847 bytes (depositor MD5
`45b7b1e3893609bc219b57a7f75dee27`; not a full-file check in this audit).
Central directory SHA-256
`279ad172b53524202092d9e2a10558bbe4171a0e8b7cdc43b6ac6fe15b627863`.
Capped HTTP 206 downloads were validated by exact Content-Range and
CRC-checked member extraction. Notes plus the selected reference and
phone candidates required 14,160,249 transferred bytes including repeated
index retrieval. All raw data remained outside the repository. The general
S1 notes and detailed acquisition entries disagree on the NovAtel trial
numbers, and the stated year differs from the reference/phone file epoch in
preflight. The frozen trial shortlist uses the detailed entries and archive
grouping, but no trial admission is asserted.

- **14,581 rows** have valid GGA checksums and fixed-quality code 4; the GPX
  has the identical row count in strictly chronological order. The largest
  coordinate discrepancy between the two exports is **0.006723 m**.
- **Every GGA epoch is exactly 18,000 ms earlier than its GPX partner.**
  GPX hour zero-padding was repaired on 11,336 rows as a text-format fix
  only, without adding or subtracting time. The independent reference
  could not pass the frozen 1 ms cross-export time gate. The strict result
  does not silently pick a clock, shift dates or seconds, or compute a
  supported-window count.
- A concrete explanation is a GPS-time field exported into a UTC-looking
  tag: [USNO](https://maia.usno.navy.mil/information/eo-values) documents
  GPS ahead of UTC by 18 s, and [NovAtel's GGA documentation](https://docs.novatel.com/OEM7/Content/Logs/GPGGA.htm)
  defines GGA as UTC. This is an inference about the two files, not proof
  of the Waypoint export configuration. A separate source/clock audit
  would test that explanation against receiver/project metadata and an
  independently timestamped phone check without selecting a time mapping
  on the hidden targets.
- The acquisition design provides a separately worn reference but only
  one designated walker. Multiple log files or multiple 24 s windows
  must not be treated as independent people. No model scores computed.

## Reproduction

```sh
python -m scripts.nantes_ppk_admission /path/to/private_cloud_scratch /tmp/n1.json
cmp /tmp/n1.json results/nantes_reference.json
python -m unittest discover -s tests
```

The aggregate result matched byte-for-byte on replay. All 48 tests passed
including synthetically injected 18 s mismatch, checksum failure, and
center-cell and endpoint timing gates. [Frozen protocol](nantes_reference_protocol.md).
