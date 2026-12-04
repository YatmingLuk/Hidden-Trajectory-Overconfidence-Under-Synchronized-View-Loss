# Dryad walking data: frozen observation-gap audit

Use the Nov 1, 2024 version of DOI 10.5061/dryad.n2z34tn5q. Verify the
server manifest and contents; use only metadata, events, position rows
and acceleration records, not coordinates in any output and not
medical attributes. Keep people, runs and devices separate. Do not
concatenate timestamps across files. First inspect one eligible sample
per logger schema for clock semantics. The deposited README notes that
position zero corresponds to testStart, while motion uses signalStart.
Implement only documented clock candidates, and fail closed if the
export/event bounds and source code do not diagnose the convention.
Do not align clocks using cross-correlation or gap coincidence. Since
clock zero documentation is ambiguous across exports, any test of the
other plausible convention is sensitivity, not a replacement truth.

Use only finite rows containing horizontal position or all three
accelerations including gravity (if a logger schema provides only the
documented gravity-removed axes, audit its support separately). Verify
strict increase on unique validity-selected timestamps and report
duplicates or reversals. Confirm from rows/documentation that exports
are asynchronous/readings, not labels synthesized on a common grid;
report what the export does not certify about native hardware timing.
Study **absence of released valid observations**, not reasons for gaps.
Crop to recorded walking interval and common bracketing support,
exclude the outside and never impute. For each stream report time
between consecutive observations >6 s for location and >0.05 s for
acceleration, following the README's strict threshold; report aggregate
counts and duration, not timestamp coordinates. Count common
non-overlapping, interior windows of duration 1, 6, 10 and 24 s,
anchored to the common support start plus a 1 ms guard; for each duration
record neither, one, or both streams empty. Each entire window must be
bracketed by valid observations for both streams. For timestamp-label
ambiguity include a gate and separate sensitivity or declare joint
support unverified. Also report distinct intersecting gap episodes
of at least 1 s so repeated windows are not mistaken for independent
missing episodes. No population inference from pooled windows. The
distance-only trundle-wheel target and public walking activity do not
establish real spatial midpoint or a subway transfer.

Source-schema check inspected the first eligible example of each named
app before computing gap outcomes. Timed Walk showed position zero
near the GNSS-ready event, while its acceleration clock starts at
signalStart. Malisa position had an event-aligned first reading at
testStart on the signalStart clock. Freeze these two mappings and
require a location timestamp within 100 ms of GNSS-ready and
acceleration duration endpoints compatible with the event (1 s
tolerance). Do not force absent clocks/streams to align. The other
zero interpretation is shown as an unverified stress variant. Both
accepted streams must have varied consecutive sampling intervals;
this disproves an exact regridded cadence but does not certify
hardware timestamps. Three gravity-inclusive axes form a valid
acceleration observation. Count duplicates after rounding to the
documented millisecond unit once, report invalid rows and reject
reversals. No use of medical status or demographic columns.
