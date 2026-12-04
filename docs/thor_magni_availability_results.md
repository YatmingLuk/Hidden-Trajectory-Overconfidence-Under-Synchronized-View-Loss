# THÖR-MAGNI: external method benchmark admission

**The pinned public package does not support the proposed real paired-view
evaluation.** This is a distribution and timing result, not an estimate of
the PMSD phenomenon. Source: Schreiter et al., [methods §§4.5–5.1.3](https://doi.org/10.1177/02783649241274794) and [Zenodo record
13865754](https://zenodo.org/records/13865754), CC BY 4.0.

A ZIP64 census found 910 files, 52 scenario trajectory tables on five days,
and 122 participant-mounted scene videos. There was no public robot RGB-D
or fisheye video among them. The paper states those robot streams are
available on request, and the bundled LiDAR README limits the openly
downloadable example to one recording; remaining LiDAR is by request.
This is about this public package, not about what the authors recorded.

The one available LiDAR recording is a genuine, auditable sample: 581
public frames over 237.702 s. All 581 points in its synchronization table
match an exact point-cloud filename time and an extant Qualisys frame
index in the corresponding 23,967-row scenario table. The largest
relative elapsed mismatch to the declared 100 Hz frame map is 6 ms;
this is a consistency check, not a measured absolute clock error bound.
A CRC-checked point-cloud member had an organized 1024 × 128 shape
and 131,072 declared and counted points. The same take includes two
wearer video files, two Tobii sync-table anchors, and some accelerometer
columns in the merged, reference-indexed table. Neither a head-mounted
video of the surrounding scene nor rows indexed by the reference prove
a separate, frame-local positional observation of the same target.
No detector, association, transform, endpoint rule, or unaffected raw
availability was validated here; do not use QTM tracks to create the
masked observations to be scored against QTM.

Admission stopped before model scoring. Even a successful LiDAR/wearable
prototype on this take could not produce independent train, calibration,
and held-out test days. The project did not contact the authors, did not
download the full archive or any video, and did not treat 581 frames as
581 independent trials. Separately, nothing in this recording verifies
a mandatory street-transfer segment.

A [bounded reader](../scripts/thor_magni_preflight.py) downloaded
23,509,959 bytes for the canonical run (of a 22.26 GB archive).
It checked exact range replies, ZIP entry CRCs and hashes, the scenario
row schema, and expected one-take pairing. Source-aggregate values
reproduced using a second read of the independently fetched selected
members. 64 regression tests passed. No raw data are committed.

```sh
python -m scripts.thor_magni_preflight /private/cloud/scratch /tmp/thor.json
cmp /tmp/thor.json results/thor_magni_availability.json
python -m unittest discover -s tests
```
