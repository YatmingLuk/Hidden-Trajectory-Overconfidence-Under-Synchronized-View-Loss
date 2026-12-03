# West Nanjing Road: pre-score geometry repair and sensitivity protocol

Round 08 remains unchanged: the original OSM graph does not connect either
entrance to any mapped way. This supplemental experiment is not a correction
to the street graph. It reconstructs a corridor with transparent simulated
access links, not a surveyed sidewalk or actual path.

Operational anchor: [Jing'an's dated route account](https://www.jingan.gov.cn/rmtzx/003008/003008003/20151106/6f5741d1-68d0-4262-ab9b-c7d3a463ccea.html)
names the two exits on their respective lines and the Wujiang Road and North
Maoming Road area. [Exit 14 photo](https://commons.wikimedia.org/wiki/File:Exit_14_of_West_Nanjing_Road_Station_in_Shanghai_2026.jpg)
and [exit 4 photo](https://commons.wikimedia.org/wiki/File:Exit_4_of_West_Nanjing_Road_Station_in_Shanghai_2026.jpg)
by Kmchang28 (26 April 2026, CC BY-SA 4.0) corroborate the signs and on-site
pedestrian surfaces: a paved frontage at 14 and a covered approach outside
4. They do not show the whole route, verify a precise threshold coordinate,
or measure the connectors. EXIF camera fixes are not used as doorway locations.
No photo or private track is redistributed. Planned passage works and fare
changes are separate from the dated operational evidence.

Use OSM's existing endpoint nodes as approximate anchors, and the explicitly
connected North Maoming Road and Wujiang Road centerline segments as the
documented corridor proxy. Wujiang Road's mapped segment allows foot access;
the North Maoming Road line is a **road centerline**, not a mapped sidewalk.
The short direct access segments are drawn assumptions; the corridor centerline
is not claimed walkable point-by-point. No manually inferred through-building
link or unverified shortcut. The implementation reads only OSM coordinates
in one local tangent plane; no camera geotag, GCJ coordinate, AI-generated
geometry, or OpenStreetMap edit. Retain the 2026-12-03 source snapshot hash,
versions and attribution. If a new source extract changes IDs/order, fail.

Before opening scores, freeze nine predeclared variants: centerline-based
orthogonal projection; independent sensitivity knobs are paired symmetric
attachment adjustments at the two ends (each −8/0/+8 m, jointly widening or
narrowing the portion of the corridor used) and a consistent lateral perturbation
(−3/0/+3 m). Numbers are stress sizes, not measured uncertainties, and the grid
does not exhaust all possible real walking paths. Use the 0/0
case as the primary reference, label every variant, and never choose a route
based on a score.

Use unchanged Round 07 model code, independent training/calibration
on procedural routes, the prior seeds and same simulated parent dynamics/noise
for all variants; all outcomes are synthetic and the speed proxy is not an IMU.
Compare each to its own matched straight control and to the 0/0 reconstruction.
Drop any parent for all variants within its direction if any geometry lacks a
2 m chord. Analyze left and right shifts separately, with fixed per-seed
nominal 90% calibration. Report informative and null worlds, all arms, and
the paired change in signed coverage versus 0/0 with a seed-stratified
parent bootstrap (2,000 draws). Inspect both direction and effect size. Treat
a change of at least 1 pp in the point estimate as a practically visible
sensitivity signal for this pilot, and distinguish it from a confidence
interval ruling out negligible change. Do not infer that direction caused
the observed contrast because the original simulator samples distinct
physical positions by direction.

Data credit: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright),
ODbL 1.0; reconstruction assumptions are explicitly added in our repository,
not sent to OSM. This cannot support claims about real calibration, actual
walking distance, direction-specific transfer times or how real passengers move.
