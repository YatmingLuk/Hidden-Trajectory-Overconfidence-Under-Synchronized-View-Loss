# Walking-app observation gaps: independent public-data audit

Source: Caramaschi, Olsson, Orchard, Molloy and Salvi,
[An inertial and positioning dataset for the walking activity](https://doi.org/10.5061/dryad.n2z34tn5q),
Dryad version 325529 (Nov 1, 2024), CC0 1.0 per dataset metadata.
The direct public file URL returned 403 and the granular API download
required a token; the public version-envelope endpoint returned the
archive. Envelope: 166,478,356 bytes, SHA-256
`3bea73ff1940c53b0437fad096871d8444eeaa4b12300af462e0d50fd9ac085e`.
Both enclosed member digests match Dryad's version manifest. The analysis
used only exported timestamp/value validity and walking event support,
without publishing individual times, positions, device identifiers or
health attributes.

## Provenance and support

The source has 203 tracks across 19 people. It lists both sensors in
146 tracks, of which **128 from 14 people** passed the event and
timestamp gates: 125 Timed Walk and three Malisa. Of 75 exclusions,
57 were missing one or both modalities according to the source,
16 had timestamp reversal, one failed compatibility with walking
events, and one had invalid event bounds. Duplicate rounded
timestamps were counted and deduplicated. The first pass stopped at
invalid event values before writing results; the correction excluded
that record under the protocol's fail-closed event rule rather than
overriding its timestamps.

Both app exports have irregular row intervals. This is evidence
against an exact display grid, not verification of a hardware
clock. The documented clock conventions are not fully resolved:
the assumed Timed Walk position origin uses the GNSS-ready event,
while raw positions already use signal-start for the inspected
Malisa case. Both timestamp hypotheses passed the 100 ms near-event
check for all 125 Timed Walk tracks; the competing origin did not
pass for the three Malisa tracks. Thus the table is a
**descriptive result under stated timestamp mappings**. An alternate,
unverified origin is explicitly tested, not estimated from results.

## Real absence of released observations

| Nonoverlapping interval | Bracketed windows | Both views empty | Only location empty | Only acceleration empty |
| --- | ---: | ---: | ---: | ---: |
| 1 s | 42,421 | 729 | 8,248 | 5 |
| 6 s | 7,054 | 111 | 185 | 0 |
| 10 s | 4,223 | 63 | 62 | 0 |
| 24 s | 1,744 | 21 | 9 | 0 |

Across accepted tracks, independently counted between-sample gaps
were 248 in location (>6 s) and 1,154 in acceleration (>0.05 s).
Intersecting them gave 14 common spans at least 1 s (eight tracks,
three people), ten at least 10 s, and four at least 24 s. These are
distinct connected spans of overlap within tests, not independent
people or independently verified physical outages. One span was
nearly six minutes. **All 21 fully empty 24-second windows came
from one individual**; removing that individual yields zero such
windows. The uncertified alternative clock gives 21/1,715 windows,
the same four long spans, and the same concentration.
No confidence interval or population rate is implied by pooled windows.

This establishes that long synchronized absences occur in the
*released ordinary-walking records* and that counting windows can
massively overstate how widely that pattern appears. It does not
identify app/background failure versus hardware loss, demonstrate a
common pattern across walkers, or establish any distribution for
same-name street transfers. Observed records are not an independent
hidden spatial reference. Seventeen accepted tracks across four
people list a continuous wheel reference, which warrants a separate
audit of clocks, reference reuse and one-dimensional target support.
Wheel distance cannot validate a hidden XY trajectory.

```sh
curl -fLsS --max-filesize 188743680 \
  https://datadryad.org/api/v2/versions/325529/download -o /tmp/dryad-envelope.zip
unzip /tmp/dryad-envelope.zip Data.zip README.md -d /tmp/dryad-325529
OPENBLAS_NUM_THREADS=1 python -m scripts.dryad_walking_gaps \
  /tmp/dryad-325529/Data.zip /tmp/dryad-325529/README.md /tmp/dryad-gap-results.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

[Machine-readable aggregate results](../results/dryad_walking_gaps.json).
41 tests passed. No paid API, GPU or user computer was used.
