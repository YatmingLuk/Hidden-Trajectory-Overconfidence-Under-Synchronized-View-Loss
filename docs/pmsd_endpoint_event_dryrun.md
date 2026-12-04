# D04: dry run of the endpoint rule on the existing two captures

Following the endpoint methods review, separate a publisher's playback
evidence from an actual traversal crossing. The archived mandatory route
and the apparent entrance identity are not a time or position measurement.
The primary convention is the crossing of a predefined, dated, directed
ground-plane street-interface line by a consistently defined traveler
reference point. Record fare gate events separately. Do not substitute a
turnstile timestamp, portal map centroid, camera angle, canopy, or first
outside frame as a ground-plane crossing. Both actual street events and
the independent timed midpoint must be bound to the same walk and with
its native A and B before a descriptive paired test.

## Re-check on exact source bytes

Re-fetched all four 5 s publisher storyboard sheets from the [Shanghai
watch page](https://www.youtube.com/watch?v=m8g004WReRs) and the advertised
MP4 from [the Guangzhou publication](https://www.xkb.com.cn/articleDetail/414771).
All five files match the earlier SHA-256 digests. Examined the relevant
Shanghai samples in both route and boundary order. For Guangzhou, used a
4 fps scan to locate the relevant segments, then explicitly decoded
adjacent original encoded frames at the two decisive edits. Two evidence
checks were kept separate: (A) visible scene and event ordering, and
(B) whether those views actually show a continuous crossing of a physical
line by the same tracked point. This is not two independent human
annotators or a measure of inter-rater agreement.

| Capture | Fare-gate exit | Street entry | Street exit | Fare-gate re-entry |
| --- | --- | --- | --- | --- |
| Shanghai L12 Exit 14 → L2 Entrance 4 | Concourse context only | 175 and 180 s publisher samples bracket an interior/exterior **state change**, not an independently timed physical crossing | 310/315/320 s samples distinguish street frontage, entrance structure, stairwell; no recovered ground-plane crossing | Receiving concourse context only |
| Guangzhou L10 F → L5 A | Gate and escalator footage, but no bound on the same traveler's gate crossing | Adjacent frames 272/273 (9.066667/9.100000 s) jump from escalator to an already-outdoor sign | Frames 765–860 (25.500–28.666667 s) show the sign/railing followed by a descending view; neither the traveler reference point nor a surveyed boundary crossing is resolved | Adjacent frames 886/887 (29.533333/29.566667 s) jump from stairwell to gate area; no crossing measurement |

The MP4 edit times are exact decoded *presentation* times, not
event estimates even with a 30 fps video. The Shanghai
timestamps index thumbnail states only; they cannot bound uncertainty
on an original capture clock. **Eight event fields inspected: two media
state brackets, four context-only fields and two definitive edit stops.
Zero verified independent crossings and zero new scoreable trips.**
The 25.5–28.667 s receiving-entry range is useful for locating a source
shot, not as a timed street exit; it is not stitched to the earlier
street scene. A precise threshold cannot be recovered by interpolating
across late or edited views.

## Implication for the next data decision

A dated operator diagram, surveyed reference, or properly localized
image may define a line in a registry before any test outcomes.
It cannot supply a traveler's crossing unless a same-run, time-linked
record shows it. The boundary audit can therefore pass route identity
while failing event adoption; the corresponding fields remain separate
in the record. A reusable original from the same walk with visible boundaries,
trace linkage and independent timed geometry could advance this branch.
A stronger route map, additional thumbnails or more edited cuts cannot
satisfy the missing evidence. No natural-uptime requirement was added to
the first controlled-deletion pilot.

## Reproduce the machine checks

Obtain the exact public files identified in the
[prior recovery audit](pmsd_two_capture_event_recovery.md); name the four
official large storyboard sheets `sh-0.jpg`…`sh-3.jpg` and the published
MP4 `gz.mp4`. Do not replace them with re-encoded copies. Only hashes,
metadata and observations are archived here, not image frames or traces.

```sh
python -m scripts.pmsd_endpoint_media_readback --media-dir /path/to/public/media \
  --out results/pmsd_endpoint_media_facts.json
```

[Event determinability matrix](../results/pmsd_endpoint_event_dryrun.json) ·
[Media facts](../results/pmsd_endpoint_media_facts.json) ·
[Findings ledger](FINDINGS.md).
