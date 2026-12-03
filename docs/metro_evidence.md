# Mandatory outdoor metro transfer seed evidence
Evidence pinned 2026-12-03. The station pair and public-street requirement are inclusion criteria,
not outcomes. A documented exit pair is not automatically a verified route polyline or permission to
treat present-day features as historical geometry. No trajectory measurements were claimed or made.

| City / station | Scope supported by source | Evidence | Geometry status |
|---|---|---|---|
| Shanghai / West Nanjing Road | Historical initial street-transfer configuration; L12 → L2 sample path between L12 exit 14 and L2 exit 4 along Wujiang Road, as described November 2015 | [Jing'an District, 2015-11-06](https://www.jingan.gov.cn/rmtzx/003008/003008003/20151106/6f5741d1-68d0-4262-ab9b-c7d3a463ccea.html) | Endpoints and street narrative only; exact dated sidewalk geometry not yet locked; article walk estimate is not a measurement panel. |
| Tokyo / Kuramae | A17 Asakusa Line ↔ E11 Oedo Line; public meeting record says riders have to surface; bureau describes surface transfer and engineering constraints | [Tokyo assembly record, 2020](https://www.gikai.metro.tokyo.lg.jp/record/public-enterprise/2020-13.html), [Toei consultation, 2025, p. 4 item 50](https://www.kotsu.metro.tokyo.jp/pickup_information/news/pdf/2025/sub_p_2025032811970_h_01.pdf#page=4), [Toei station map](https://www.kotsu.metro.tokyo.jp/subway/stations/kuramae.html) | Explicit street requirement; pin direction-specific exit pairing and passable sidewalk segments before producing geometry. |
| Guangzhou / Wuyangcun | L5 ↔ L10, documented temporary out-of-station operation; later tunnel construction cannot be read as tunnel opening | [Public operator briefing relayed at preview, 2025-05-22](https://huacheng.gz-cmc.com/pages/2025/05/22/SF1386486685b1e974d36b4b0f87a8cb.html), [dated operating guidance, 2025-08-18](https://static.nfnews.com/content/202508/18/c11632789.html?enterColumnId=10320) | Hold pending publisher's direction-specific geometry and date-of-interest validity. Fare grace period is not walking time. |
 
## Geometry replay gate
For each permitted route, record date/direction, exact entrance identifiers, gate and street
boundaries as distinct semantics, provenance for each edge, coordinate CRS, and separate
status for routing/exposure/time. Predefine straight versus corner episodes from signed heading
changes and the distance from a turn to the target time; define thresholds without inspecting
scores. Match length, movement duration, eligible-offset distribution, stream budgets and
endpoint information as far as possible or report support differences. Use held-out station
geometries rather than splitting adjacent windows from the same station across calibration/test.
Only independently known synthetic trajectories may serve as replay targets; a GIS centerline
does not recover the position of any actual passenger.
