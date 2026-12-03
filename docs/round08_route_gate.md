# Round 08 frozen geometry decision

Freeze the choice and exact map before model outcomes. Use the same released
Round 07 estimator, simulator, seeds, sample counts and supported mask arms.
The target is geometry sensitivity, not real-world passenger calibration or a
second statistically independent dataset. Enforce a connected pedestrian graph;
never add an edge to reach a nearby entrance from a road centerline.

## Shanghai: eligible operating case, no verified path from this map extract

The [2015 Jing'an account](https://www.jingan.gov.cn/rmtzx/003008/003008003/20151106/6f5741d1-68d0-4262-ab9b-c7d3a463ccea.html)
identifies Line 12 exit 14 near Maoming North Road and Wujiang Road, and Line 2
exit 4 as the corresponding outdoor walk for this pair. The
[Shanghai transport authority's out-of-station transfer FAQ](https://jtw.sh.gov.cn/zsk/20210707/e9b74f0f9aff4e70819586a5f0cefe11.html)
lists the line pair. The [July 2026 approval notice](https://www.shanghai.gov.cn/nw15343/20260703/34ae6a8618fa447082256b5f2d1873ab.html)
concerns construction of a future cross-line passage. The
[November 2026 Shanghai Metro fare notice](https://cmp.whlyj.sh.gov.cn/CMP/news_view.ac?id=cfc0e0dc94c54753b93fccb733bccc5a)
supports virtual fare transfers from December 1; that is not an indoor passage opening.
We found no official opening for the passage by the audit date. Do not use this as
evidence for every possible line pair or that the street layout has been unchanged since 2015.

In the December 3 OSM extract, both labelled street entrance nodes exist but each
is unconnected to any mapped way. Wujiang Road is present; it cannot repair the
endpoint gaps by itself. Thus Shanghai remains a documented qualifying case but
fails the geometry gate in this source. No Shanghai route distances, coordinates
for an invented path, or simulation scores were produced.

## Fallback: Tokyo Hongo-sanchome Marunouchi M21 exit 2 → Oedo E08 entrance 3

[Tokyo Metro's exit guide](https://www.tokyometro.jp/station/hongo-sanchome/index.html)
identifies exit 2 for the Toei Oedo transfer. [Toei's station guide](https://www.kotsu.metro.tokyo.jp/subway/stations/hongo-sanchome.html)
identifies E08 and shows its exit side; the [operator's accessibility guide p. 50](https://www.kotsu.metro.tokyo.jp/subway/kanren/pdf/barrierfree_guide.pdf#page=50)
describes a surface transfer to the Marunouchi line. The OSM version-pinned
endpoints connect through a single retained path under the unchanged filter.
The line identity comes from the operator guides and exit labels, not generic
building tags in the volunteered map. Geometry is **160.94 m** along the
recorded graph path versus a **59.85 m** chord, with four ways and eight edges.
This is a connected outdoor geometry for simulation only: the large detour
over its chord is not evidence of an operational detour or that riders avoid a
potential shorter footway missing from the extract. No route is claimed optimal
over the actual street network; no stair, fare-gate geometry or duration is inferred.

Both exports are dated 2026-12-03. © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright),
[ODbL-1.0](https://opendatacommons.org/licenses/odbl/1-0/). Results hold map object
versions and source digests. Operational sources are only cited, not republished.
