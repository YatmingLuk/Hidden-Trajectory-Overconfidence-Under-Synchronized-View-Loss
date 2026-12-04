# S3/S8 natural-gap admission: listener health and confirmed endpoints

Freeze this deterministic **software** replay before running its fixtures.
The actual clock uncertainty, drift, gap, and heartbeat limits must be
verified and then frozen from a field pilot. The values below are fixture
settings, not an approved logger or a result about a transfer site.

Inputs: independently measured street entry/exit (a,b) and event/reference
match flags; each listener's boot/session, consecutive monotonic reports of
subscription and write health; separately generated supervisor challenges
and independently recorded acknowledgements tied to listener/session/
sequence/token; paired native-clock/common-clock anchors with source
quality and a certified error bound; original observations on that
validated clock; separately documented stoppage intervals.

1. Construct piecewise linear clock alignment only within consecutive
   valid anchor pairs: no extrapolation, reverse/jumping timebase,
   unacceptable drift/span, unhealthy anchors, or excessive error.
   Chronological data delivered out of order fail closed.
2. Qualify neighboring reports only for the same listener/boot/session
   with consecutive sequence, gap at or under the cap strictly below
   the analysis grid, healthy registration and successful writes, no
   transitions, and an admissible independent, timely acknowledgement
   identity on both reports. A documented fault between reports also
   breaks the span. Join verified adjacent spans inside the same
   session, trim each resulting span at both ends by the alignment
   error bound. Do not fill a gap or join across sessions.
3. In [a−Δ, b+Δ], use complete grid cells only, with the grid
   anchored at a. Require independent qualifying street events and
   both listeners verified active throughout the comparison interval.
   Observations on either side cannot certify uptime. Separately
   flag independently documented interruptions, unknown/unverified
   listener or clock status, and event/reference match failure.
4. In an assessable trip, identify an originally empty cell in both
   views that overlaps the open street segment by positive duration.
   Then track the run outward in verified cells until the first
   original observation in either view closes each end. Never use
   an artificial mask, a clipped acquisition boundary, or a failed
   status check to confirm an endpoint. If an end is unconfirmed,
   count a censored run. Otherwise aligned means that both actual
   run ends are within one grid cell of the corresponding event.
5. Report attempted/assessable/unassessable and reasons; observed
   overlap over assessable; aligned, unaligned, and censored runs
   over observed runs; classify an overlapping trip as aligned if any
   run aligned, otherwise censored if any is censored, else unaligned.
   Keep zero denominators and return undefined fractions as null.
   This natural-log branch tests whether the laboratory's simulated gap
   resembles a field event; it is not the S7 model contrast.
