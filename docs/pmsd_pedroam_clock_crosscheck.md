# F36: cross-app phone-clock witness for the screened PedROAM walks

S5/S6 requires A and B in the same temporal cells. F35 found native
GPS fixes and SensorLogger acceleration in separate handset apps.
Repeat a read-only phone-clock check without changing any offsets,
scores, alignments or calibration/test roles.

Compare Android GNSSLogger non-mock fused-location callbacks with
SensorLogger Location rows, matching unique horizontal coordinates at
eight decimals with no time gate. The fused stream is used for clock
diagnostics only; the model-side A channel remains native GPS-only
Fix and the reference remains the independently measured rover/board
trajectory. SensorLogger Location and uncalibrated acceleration use
the same median time-minus-elapsed offset to within a few nanoseconds in
both archives. That checks the exported shared timebase, not the
physical callback latency of the accelerometer.

- **P04:** 3,165 unique shared fused fixes pair across the apps.
  All timestamp differences are below **1 ms** (p95 absolute 0.943
  ms). No shift was fitted. This supplies a direct witness that
  the two applications' exported clocks agree on the same observations
  in this session.
- **P02:** Neither GPS nor fused location produces a shared coordinate
  at seven decimals, so this particular exact-record witness is
  unavailable. Pairing only on already specified UTC within 1 s
  gives a median spatial separation of 6.96 m and p95 of 24.00 m
  for fused versus SensorLogger locations. These are two position
  streams with potentially different solutions, not evidence of
  a known clock offset. Preserve the published alignment and label
  this additional clock evidence as unavailable for P02.

Thus prioritize the 12 mirrored P04 windows for the first
permission-cleared replay. Keep P02's 88 mirrored windows as a separate,
technically supported candidate until the collection-side clock
convention is documented. PedROAM's project data license remains
pending. S1 calibration, including TEST_03 and all held-out scores remain unchanged.

```sh
python -m scripts.pmsd_pedroam_clock_crosscheck ped-0423.zip P04 --provider flp
python -m scripts.pmsd_pedroam_clock_crosscheck ped-0422.zip P02 --provider flp
```

[Aggregate clock diagnostics](../results/pmsd_pedroam_clock_crosscheck.json).
