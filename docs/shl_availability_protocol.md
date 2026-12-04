# SHL preview: frozen one-day observation-availability protocol

Use original preview, not the chronologically merged challenge files,
to avoid interleaving two people's records. Choose the earliest date
among preview users 2 and 3 whose archive directory has a nonempty
tunnel annotation file. A nonempty file is an annotation opportunity,
not evidence of a positive tunnel label. Use only Hand position;
co-carried phones are not independent visits.

Use native time stamps for valid finite location rows, GNSS status
callbacks, and callbacks listing at least one satellite entry (not a
navigation fix). The provider of the location field is not assumed.
For dense labels (10 ms grid), collapse same coarse label into runs,
keeping unknowns as boundaries. Primary boundary search: a subway-run
entry or exit with walking on the adjacent side or separated by only
stillness of at most 120 s. Secondary candidate: allow additionally
unknown intervals within the same budget, mark it separately. Keep a
census of distinct subway episodes and entry/exit labels, not a sample
count based on phone rows.

For boundary-centered 24 s windows, count per-stream valid arrivals and
gaps with timestamps bracketing the queried window inside the same day.
A center-straddling gap means the time difference between consecutive
observations on either side of the center, not documented receiver
downtime. For controls select the nearest center on the boundary's walk
side (within 10 min) with 24 s all coarse walking, at least 24 s clear of
*any* subway run; do not match on sensor availability. Report the same-day
overall subway vs walking 1-second valid-position/satellite occupancy and
gap durations as descriptive context; accept only seconds wholly labeled
as the respective activity (no boundary bins). No raw travel times,
locations, routes or trace identifiers beyond the source archive selector
are published. The 100 Hz label grid is not native IMU uptime; no large
motion member is required because the published release neither documents
native per-sample IMU arrivals in these exports nor supplies an independently
tracked midpoint. No synchronized-loss rate or PMSD score is claimed.
