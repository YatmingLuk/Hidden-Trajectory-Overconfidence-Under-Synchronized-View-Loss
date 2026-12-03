# Round 17 frozen cross-source walking diagnostic

Use the six released ULISS traversals (two source-defined people), article and
deposited README, no selection by scores. The README specifies local North
(x), East (y) and common GPS time-of-week. It does not give a global origin;
it also omits explicit coordinate/acceleration unit labels. Use a *fixed*
candidate of metre and m/s² scale only, with the source axis order, no fitted
rotation, scale or clock shift. Treat the result as a startup-aligned
foot-reference test, not geodetic validation of a handset trajectory.

Use GPS NAV-PVT fixes anchored by WGS84 geometric ENU with zero altitude
(altitude is unused by this horizontal test). Swap the foot axes into east,
north. Under the documented 40-second static start, define time zero as
the later first timestamp of A, B and reference; use the first 20 s only to
estimate a two-component median translation from paired reference and GPS
fixes (max bracket 0.5 s). The next 20 s are a separate test, not used for
fitting. Require at least 10 matches in each, static foot path radius about
its median ≤2 m p95, median uncorrected-within-split acceleration vector norm
in 8–12 m/s² for both startup splits, and median translated separation in the
second split ≤5 m. Units are corroborated rather than author-certified.
Hold out the first 24 s after the 40 s start as a motion check, not scored:
require ≥12 matched fixes, foot displacement p90 from the median of first
five pairs ≥5 m, median translated separation ≤10 m, and RMS mismatch in
displacements from first-five medians ≤max(5 m, 0.5×RMS foot displacement).
This corroborates the fixed frame and scale without fitting on moving
targets. Failed runs are not scored; no substitute projection or retry with
a fitted rotation. These screen thresholds are deliberately coarse, not
error allowances for the truth target.

In later R03 grid-aligned windows (same R03 integer phase and 24-second
spacing, no rephasing) use identical R16 visible handheld endpoint
tolerance, chord, mask budget, controls and no-fit estimators. At nominal
and shifted target labels require reference start/mid/end brackets ≤0.5 s.
Use the same window and fixed predictions for label stresses ±1 s, and
report common truth perturbation bounds ±0.25/0.5/1 m as sensitivity, not
physical guarantees. Use equal-window aggregation within each person;
also report both cohorts separately and an equal-person summary only when
both appear. No statistical generalization or participant-disjoint training.
The foot tracker is physically displaced from the handheld sensor, and
the true geometry during gait is not measured. No raw outputs are published.
