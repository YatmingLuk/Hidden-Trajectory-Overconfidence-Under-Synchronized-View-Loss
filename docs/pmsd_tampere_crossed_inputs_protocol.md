# F13 protocol: cross the two simultaneous inertial streams

Follow [F12](pmsd_tampere_frozen_neural.md). The two phones observed the
same rover walk, but their fixed-model results diverged. Test whether
that contrast changes when the inertial view alone is exchanged, keeping
the position measurements, observed endpoints, target projection and
all non-inertial inputs fixed. This is a same-walk sensor-input intervention,
not a claim that devices or mounting were randomly assigned.

Use all 46 Q=1 common windows and exactly the common signed offsets from
F11, unchanged. Pair inputs by shared window and signed offset, never by
positions or scores. For each choice of position stream (Pixel / OnePlus)
and each choice of inertial stream (Pixel / OnePlus), keep the phone-only
A chord and its associated target, take B values and flags from the B
donor after its own unchanged raw budget and mask, and score the
hash-identical F09 full model with its old S1 pad, both raw and padded.
Record how many payloads differ in the B present flags; include a
flag-identical check so a numerical B change can be distinguished from
natural missingness. Reproduce both native diagonal results first.
For the mask-only negative control, require invariance to value
replacement whenever the B flags are identical. Compare coverage,
point MAE and proper interval score within fixed A, and retain both
signs and both physical walks. Never pool devices as independent
samples. If the pattern follows position stream rather than B,
position measurements, endpoints and scoring projection still move
together: do not claim that the coordinate frame alone caused it.
No refitting, new calibration, independent-person inference, or metro
transfer claim.
