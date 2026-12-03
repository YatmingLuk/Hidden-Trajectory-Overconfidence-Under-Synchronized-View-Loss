# Round 06: Nantes reference qualification and Kuramae street graph

These are two independent evidence tracks. A real street layout is not a recorded walk. A walking reference from Nantes is not a metro interchange observation.

## Nantes S4: reference-only preflight

The [CC BY 4.0 Nantes release](https://doi.org/10.5281/zenodo.12566912) describes Android logs and concurrent ULISS instrumentation. We used published metadata and both S4 AWINDA position exports plus S4/A1 companion KML/MAT. All reads were bounded ZIP byte ranges with member CRC and SHA-256 checks. No full archive, phone or camera stream was staged.

The CSV gives time of week, latitude, longitude and altitude, not an absolute time anchor, horizontal error bound, or a synchronized observation identifying the logged Android phone and a point on the body in a common frame. The companion A1 KML gives a single geographic line but no time elements; the MAT contains one position array (`p_awinda_compare`, 4892 × 3, from SciPy's `whosmat`), not an explicit clock or transform. Geographic agreement between same-release exports is a consistency check, not independent accuracy. The top-level notes specify March 2024; S4 local notes say March 2023. The A1 handset filename in the central directory starts with a March 2024 date, but does not calibrate the reference clock. The S4 notes describe a walk out and back, with both runs assigned to one participant. No phone/reference match, mask support, coverage metric or independent cohort is claimed. Do not resolve the year or an offset by selecting the alignment that minimizes point error or maximizes window eligibility.

The reference-only window check uses the same 24-second window and reference bracket limits as Round 05, relative to the documented TOW column interpreted in seconds. It only checks that start, midpoint and end are available and the endpoint chord is at least 2 m. An eligible reference window is not necessarily a usable phone/reference pair.

Measured: seven archive members, 2,595,744 archive bytes. A1/A2 are regular 60 Hz exports with
57,752 and 46,854 positions and near-closed full-recording chords of 0.23 m and 0.36 m.
Their local geometry passed in 38/38 and 30/31 windows, respectively. All 482 sampled A1
KML vertices occurred verbatim at a CSV position at the stored horizontal precision
(the nearest-position p95 was 0 m). This corroborates a shared geographic representation,
not a second sensor and not the accuracy of the shared position.

## Tokyo Kuramae, A17 ↔ E11: one mapped pedestrian path

The [Toei station page](https://www.kotsu.metro.tokyo.jp/subway/stations/kuramae.html) identifies the same station name and the two lines, Asakusa A17 and Oedo E11. The [Tokyo Assembly record](https://www.gikai.metro.tokyo.lg.jp/record/public-enterprise/2020-13.html) describes the mandatory ground-level transfer, and the [Bureau's 2025 consultation response, #50](https://www.kotsu.metro.tokyo.jp/pickup_information/news/pdf/2025/sub_p_2025032811970_h_01.pdf#page=4) documents the obstacles to building an underground connection. [EcoMo's accessibility directory](https://www.ecomo-rakuraku.jp/ja/station/%E8%94%B5%E5%89%8D/) also lists the surface connection in both directions and distinguishes ground exits from fare gates. No assumption that the 2020 distance estimate used these exact exits.

The date-stamped geometry probe used an [OpenStreetMap API extract](https://api.openstreetmap.org/api/0.6/map?bbox=139.7898,35.7024,139.7931,35.7063) on 2026-12-03. A2 is mapped to Asakusa and A6 to Oedo. On the mapped graph, the shortest available link under this particular filter is **295.91 m**, versus **221.02 m** for the direct horizontal chord. It has 16 edges across nine explicitly connected footways, including three mapped crossings. We permitted only footway/path/pedestrian ways with no explicit covered, underground, indoor, or access exclusion; shared OSM nodes are necessary, with no added connectors or road-centerline shortcuts. Missing tags are not proof of a field condition. This gives one plausible street geometry for a held-out controlled scenario, not an observed trajectory, a universal transfer distance, a claim about accessibility, headway, popular route or timing, or a gate-to-gate metric. Gate geometry, optional entrance choices, map completeness and elevation are not covered.

Derived OSM geometry in `results/round06_kuramae_geometry.json`: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). The result records map-node coordinates, ordering, map object versions and download hash. Operational evidence is separate from the open map derivative. Source maps and publisher files are not redistributed.

## Reproduction

```sh
python -m unittest discover -s tests -v
python -m scripts.nantes_reference --raw ../raw/nantes --out results/round06_nantes_reference.json --download
python -m scripts.kuramae_geometry --raw ../raw/kuramae-osm.xml --out results/round06_kuramae_geometry.json --download
```

Omit `--download` to recompute using the same local source bytes; a new live OSM extract need not reproduce the original bytes or route. Tests reject an underground shortcut and a broken link; they also reject repeated reference timestamps and chords that do not define a meaningful projection.
