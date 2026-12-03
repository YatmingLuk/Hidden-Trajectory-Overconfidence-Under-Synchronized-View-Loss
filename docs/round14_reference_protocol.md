# Round 14 predeclared reference-only triage

Before looking at new candidate data, search the processed RTK tables in
the TU Wien April CC BY 4.0 archive, not the associated smartphone logs.
Extract the exact filename-matched published reference and measurement
description for each run with a processed reference. Count missing
sources separately. Check the description's UTC line and require the
kinematic tag; do not infer a pedestrian mode or a distinct person.
For a parsed reference require one declared winter CET conversion,
a monotonic time axis and reference overlap consistent with the
description. Do not solve time offsets from geometry or scoring.

Reference-only geometry screen: 24 seconds, non-overlapping and starting
30 seconds after recording startup on the same integer grid. At start,
midpoint and end require brackets at most 1.25 seconds apart, and a
nominal horizontal chord of at least 2 m. Use phase-measured RTK and
reported CQ2D ≤0.10 m at every bracket. Check exactly the same proposed
window with both reference label perturbations of ±1 second; the stable
count requires all three clock variants pass. CQ2D is a reported
quality index, not a proven accuracy bound. No GNSS/IMU support or
model prediction is used to choose a reference run.

Candidate threshold: at least four stable reference windows and at
least half of attempted windows stable. If qualifying archives include
a new run with a Pixel 7 Pro original text log (excluding R13 datasets
11 and 27), pick a single candidate by stable count descending, then
stable fraction descending, then dataset number ascending. Download no
other phone log. Run ordinary independent same-session clock and mask
checks with fixed role plus quality gate; do not choose by model score.
The reference-only grid is anchored to the reference first epoch and
may differ from the final shared phone/reference time support.

Keep numbers by date and rig run, not splits of people or arbitrary
windows. Measure source scan costs and keep raw data off repository.
The preflight uses at most 6 MiB of archive ranges plus at most 12 MiB
for the one follow-up phone range. This is an efficient source selection
gate for a data-availability question, not a representative sample,
field tracking evaluation, or coverage estimate.
