# Mobile-GVIO candidate: selective download and capacity check
Pinned public release [Zenodo record 24711981](https://doi.org/10.5281/zenodo.24711981),
CC BY 4.0. Outdoor-1 has a 5,822,210,706-byte ZIP. A two-range probe retrieved only
315,085 bytes and verified the CRC of the independent reference member (3,950 lines).
No raw positions are included in this repository. Its approximately 5.82 GB compressed
ROS bag expands to 10,890,852,043 bytes, above the current safe disk budget if materialized
alongside the download. Do not download/extract the complete ZIP into the working volume.

Only the reference file was read. Position and acceleration streams, their clock and
frame alignment, participant grouping and mask availability have **not** been verified.
This is not a strict metro transfer dataset and is not yet a qualified replication or
training source. Next: extract only GNSS, IMU and metadata by streaming the bag without
retaining images or the decoded bag, after a small bounded parser check; in parallel
screen alternatives with independent participant-level support.
