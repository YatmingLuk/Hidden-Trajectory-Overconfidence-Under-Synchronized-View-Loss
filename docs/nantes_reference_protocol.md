# N1: Nantes phone/motion versus separately measured 2D reference

Source: Grenier et al., [Zenodo v1](https://doi.org/10.5281/zenodo.12566912),
CC BY 4.0. Narrow source check before any score: open-sky S1 A7–A10, one
recorded walker in this scenario, one prespecified phone stream (GP7) per
acquisition. No device, route, or participant identifiers in the aggregate.
The S1 general comment and header date conflict with its detailed
acquisition-level NovAtel entries and archive folder grouping. The detailed
entries, grouping, absolute epoch support, and continuity/plausibility
checks all matter; reject nonoverlap rather than "correct" a clock by
looking at modeled midpoints. This does not establish any mandatory
street transfer. Other scenarios are not mixed into the denominator.

1. Download named members only by exact validated byte range; CRC, member
   SHA and aggregate manifest of checks, no whole archive or data publication.
   Use non-resampled Mimir Fix (GPS-provider rows only) and ACC_UNCAL axes.
   Check the measured sensor clock against Fix elapsed-realtime/UTC pairs
   when those columns survive; evaluate the duplicated UTC/elapsed offset
   at up to 250 ms p95 disagreement. If only lossy UTC survives, quantify
   availability but do not promote that mapping to verified.
2. From the separately worn NovAtel solution require valid strictly
   increasing timestamped positions and corroboration between UTC GPX
   timestamps and GGA time-of-day/coordinates on a matching dated series.
   Use checksum-valid GGA RTK-fixed rows as primary reference, not a
   smartphone fix, interpolated waypoint, float, or unconstrained KML route.
   The shared PPK stream may span gaps between runs; never count it as an
   independent acquisition or person per phone stream. Do not shift the
   reference to optimize an agreement metric or correct a date.
3. Establish absolute common overlap before attempting any pairing. As a
   frozen gross mismatch gate, use only the first 30 s of overlap, require
   at least 10 phone GPS fixes within 250 ms of fixed reference, and require
   median horizontal discrepancy <=15 m (sensor and head mount differ).
   Do not use these seconds in test windows or fit any spatial translation.
4. Then lay nonoverlapping 24 s UTC-grid windows after the startup period,
   require originally present GPS and acceleration in q=12 and use the
   standard centered 10 s block and exact row-count/occupied-cell budget
   for shifted acceleration. A fresh reference sample within 250 ms of
   begin, q and end is required at nominal time; rerun the gate with the
   same windows at +/-1 s and record the intersection. No reference
   interpolation, no trajectory score, no model or coverage claim in this
   round. Group counts by acquisition, not devices or windows as people.
5. A separate phone and surveyed head antenna are physically distinct,
   but a moving phone versus head has a lever arm. Agreement across
   exports is a lineage/clock consistency check, not a proof of centimeter
   truth. Broad-period stationary points, manual corrections, or unknown
   date cases are not admitted to any future metric without explicit bounds.
