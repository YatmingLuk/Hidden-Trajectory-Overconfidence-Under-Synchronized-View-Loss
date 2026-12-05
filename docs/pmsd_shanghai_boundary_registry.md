# Shanghai: confirmed street-interface convention for L12 Exit 14 → L2 Entrance 4

A local route reviewer confirmed the two interfaces on a reference-photo
annotation on 2026-12-04. This extends [D04](pmsd_endpoint_event_dryrun.md)
on the **spatial definition**. A subsequent viewer pass adds approximate
playback locators below, not a capture-clock validation or surveyed coordinates. The [opening-era
Jing'an account](https://www.jingan.gov.cn/rmtzx/003008/003008003/20151106/6f5741d1-68d0-4262-ab9b-c7d3a463ccea.html) corroborates the directional portal
pair and use of Wujiang Road. The more specific turn description comes
from the local annotation, not a claim that the official account
verifies the same person's steps.

| ID | Accepted interface | Existing playback context, not crossing time |
| --- | --- | --- |
| A · enter street segment | Leave L12 Exit 14 by crossing the meeting line of the lowest exterior stair and the flat street-side pavement. | 2:55 and 3:00 are archived indoor/outdoor state samples; neither timestamps the crossing. |
| B · leave street segment | Enter the stair portal under the L2 Entrance 4 sign. The preceding covered recess remains part of the route; do not end the street segment at its outer edge or at the fare gate. Use the fixed stair portal, not the railing queue. | 5:10, 5:15 and 5:20 index approach/entrance/stairwell context; they are not a measured crossing bracket. |

The local route reading is North Maoming Road on the West Nanjing Road
side (not the Weihai Road end), then Wujiang Road, then the first
available right toward Entrance 4. It does not reconstruct a metric
walking path or tie the confirmed interfaces to a dated survey. The
reference photos for [Exit 14](https://commons.wikimedia.org/wiki/File:Exit_14_of_West_Nanjing_Road_Station_in_Shanghai_2026.jpg) and [Entrance
4](https://commons.wikimedia.org/wiki/File:Exit_4_of_West_Nanjing_Road_Station_in_Shanghai_2026.jpg) (Kmchang28, CC BY-SA 4.0) show the physical
features but are not frames of the [audited walk](https://www.youtube.com/watch?v=m8g004WReRs).
The B line in the review figure was approximate because rails partly
obscure the threshold. No photographs or video frames are republished here.

## Follow-up: locators supplied after viewing the published video

| Event | Viewer-reported playback locator | Status |
| --- | --- | --- |
| A | [3:03](https://www.youtube.com/watch?v=m8g004WReRs&t=183s) (183 s): last step to exterior pavement | Single approximate playback mark reported by the reviewer |
| B | [5:16](https://www.youtube.com/watch?v=m8g004WReRs&t=316s) (316 s): stair portal, not entry into the covered recess | Single approximate playback mark reported by the reviewer |

These marks point to the crossings as interpreted by the reviewer. No
before/after frame pair, tracked reference point, or continuity check
was supplied with the marks. They are not frame-verified brackets.
A's 3:03 mark is later than the 2:55–3:00 storyboard state change; the
state change was never a bracket for crossing the final stair line.
B's 5:16 mark falls in the earlier portal-to-stairwell playback
context. The arithmetic difference (133 s) is on the published player
timeline only; continuity and capture-clock equivalence have not been
established. Do not use that difference as measured street duration
or derive a time-aligned reference midpoint from it.

For replay, distinguish the agreed interface from actual same-traversal
crossing time and position. Recover those events only from evidence
bound to the original walk and its capture clock, then join the native
two-view inputs and independent timed midpoint. Keep playback marks
separate from capture-clock times. No new capture-clock endpoint time, ground
truth, timing distribution, model score or admitted field trip is
asserted. The [joint clock/boundary fixture](pmsd_endpoint_branch_fixture.md)
still governs what must be recomputed once field observations exist.

[Machine-readable boundary record](../results/pmsd_shanghai_boundary_registry.json)

## 2026-12-05 follow-up: continuity and midpoint annotation

The local reviewer watched the same [L12 Exit 14 → L2 Entrance 4 clip](https://www.youtube.com/watch?v=m8g004WReRs) and reports normal playback speed and no cuts over the street segment. This is a reviewer observation, rather than an independent source-frame or timebase audit. With the existing approximate marks, the nominal elapsed time is **133 s** (316 − 183); its temporal midpoint is **249.5 s (4:09.5)**. This falls between the archived [4:05 and 4:10 preview anchors](pmsd_two_capture_event_recovery.md), which independently show the exterior segment but do not resolve the precise point or establish continuity. The 4:57 doorway annotation stays separate from the 5:16 signed stair-portal mark.

At 4:09.5 the reviewer locates the traveler along **North Maoming Road on the 福建馄饨王 storefront side**, on the street edge in front of the shop, before the Wujiang Road junction along the reported walking direction. The reviewer's follow-up crop narrows the earlier red search area to the small green box at the storefront-side edge of the North Maoming Road road symbol. Use the green box as the reference locator, not the enclosing red box or the restaurant's map pin. Record it as a local, same-clip localization cue. Neither a geographic coordinate nor a metric error bound is inferred from the marked rectangle. No supplied imagery is republished.

**Decision:** the clip now has a reviewer-confirmed timing sequence and a specific midpoint landmark for reference development. The earlier source audit found no linked camera original or sensor sidecar, and a fresh exact-video-ID search for an original/GPS/IMU attachment found no verifiable companion. This is not evidence about what the creator may hold privately. No source frame, camera timebase, or new sensor file was obtained. If a same-take native location/IMU companion with verifiable clock provenance emerges, check the independent visual position bound and eligible equal-budget pair before scoring. No new field score or repeat timing is claimed. This advances the field evidence lane in the [results spine](pedroam_calibration/PMSD_RESULTS_SPINE_EN.md), not either ML pilot.
