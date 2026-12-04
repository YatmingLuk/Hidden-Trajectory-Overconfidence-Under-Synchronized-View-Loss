# Shenzhen station-transfer archive and Mobile-GVIO route audit

Checked 2026-12-04. **New formally admissible trips: 0.** Route-level evidence and dataset eligibility remain separate.

| Directed observation | Date and evidence | What it establishes |
| --- | --- | --- |
| Hongling South, Line 9 → Line 11 | [City launch notice, 2025-12-28](https://m.thepaper.cn/newsDetail_forward_32268336) says lines 9/11 required surface transfer at opening. [April 2026 field report](https://static.nfnews.com/content/202604/23/c12366650.html?enterColumnId=3124): Line 9 exit C, two zebra crossings, then second screening and a fresh tap-in; the [operator response](https://www.sznews.com/news/content/2026-04/15/content_32016603.htm) names Line 11 entry E as part of the proposed virtual-transfer example. | Strong dated route provenance. The field and city articles report roughly four minutes but do not establish independent repeated runs, both directions/walking periods, or an identical surface-only stopwatch protocol. |
| Futian Checkpoint, Line 4 → Line 10 | Same April field report: Line 4 exit B, one public crossing, Line 10 entrance C. | Observed street route. Reported roughly two minutes is tap-out to the next line's security check, not street-only elapsed time. Check unpaid indoor alternatives on the source trip's date before formal inclusion; alternative transfer at a different station is not evidence of an indoor path at Futian Checkpoint. |
| Hubei, Line 2 → Line 5 | Same field visit used an underground public passage despite leaving the paid area. | Negative route control; not the study population. |

The [Shenzhen city release for the April 26 rollout](https://m.thepaper.cn/newsDetail_forward_33069136) describes 60 sign changes, including 40 at Hongling South, based on footfall and walking routes. It publishes route graphics and one timing description, not the underlying person-level run sheets or logs. The [Line 11 Phase II environmental report, §2.1.3](https://www.szmc.net/SMARTC/upload/file/20200603/1591171065604018225.pdf#page=38) publishes future-year ridership predictions rather than observed durations. The [Luohu public planning notice](https://www.szlh.gov.cn/zwfw/zffw/tzgg/content/post_11347183.html) is a plot-plan change, not an interchange field annex. The [city's published line roster](https://opendata.sz.gov.cn/data/dataSet/toDataDetails/29200_63800001) lists station names by line; the [public science data catalogue](https://www.nbsdc.cn/general/dataDetail?id=683de9c5195d261233189728&type=1) describes 15-minute station counts. Neither is a linked street-walk record. Searches by project/rollout terms, line pairs and data-deposit terms did not locate native phone streams, independent timed position and linked gate/street events on the same walk. No up-to-date connector opening date was verified.

## Mobile-GVIO: small-file geographic check

The [authors' release](https://github.com/SZU-Rob-IPNP-Lab/Mobile-GVIO-Dataset) enumerates seven sequences: three indoor/outdoor, two outdoor, two indoor. It describes separate iPhone GNSS, Honor native inertial, and LiDAR/IMU Fast-LIO2 reference. That sensor design could satisfy several measurement fields in the abstract, but release notes do not identify a metro line pair or gate crossings. The reference is a local trajectory; clock/calibration/origin needed for scoring were not tested.

Downloaded and visually inspected all four public satellite overlays in the cloud (4,166,009 total bytes), using `curl -fsS` against the publisher's raw GitHub README-linked JPEGs, then `sha256sum *.jpg`. IO-1, IO-2 and Outdoor-2 depict campus-side paths and buildings in the same longitude band around 113.93 E; Outdoor-1 is an athletics oval. These are inconsistent with either Shenzhen test route (Hongling South near 114.10 E), not merely route names omitted from the README. IO-3 has no such public overlay in that README and remains **unresolved**, not excluded by inference from the other files; indoor-only sequences do not meet the street criterion. No bulk ROS archive download.

```text
c23ce210a12cdc7d464fbd5380c94563ed73927101bc9a915969683ebe92791b  io1_satellite.jpg
9c60858f36dce27512d07c3acecca4cd5508c4a3610ab705fbb2aea728d18076  io2_satellite.jpg
ba444fba433e5c9e10b30ff7169ba4692bba77f2eaec4a9280f3586c75526940  outdoor1_satellite.jpg
99e0cd5066a98f2b86523c458155bfe7770c477920553cbff67dfc0489e283ea  outdoor2_satellite.jpg
```

## Next regional cross-check started in the same pass

Guangzhou's [Wuyangcun Line 10 F → Line 5 A](https://www.xkb.com.cn/articleDetail/414771) and [historical Pazhou Line 11 F → Line 8 A](https://news.dayoo.com/guangzhou/202412/20/139995_54763700.htm) are distinct archive handles. Each published dispatch is an individual field demonstration, not a time-stratified repeat set. Pazhou used a surface weather shelter; public-street status needs confirmation under the study definition. Wuyangcun's [May 2026 report](https://huacheng.gz-cmc.com/pages/2026/05/08/1ce94bde016e40eb91d1e10a4d0dc43c.html) is a notice of construction, not operation. No calls to paid services or external contacts.
