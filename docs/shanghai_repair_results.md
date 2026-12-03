# West Nanjing Road corridor reconstruction: measured sensitivity

The [protocol](shanghai_repair_protocol.md), nine route geometries and replay
entry point were committed before scoring. We did not edit OSM, obtain real
passenger observations, or use a paid API. The checkout-only fixture preserves
the original OSM topology audit: both entrance nodes are still disconnected.
The test below uses added synthetic access links and a named surface corridor
proxy, not a newly verified sidewalk path.

The OSM endpoint chord is 89.04 m. The reconstructed main path is 169.36 m,
including assumed endpoint links of 12.00 m and 22.22 m to mapped road
centerlines. Across the nine variants the assumed arc is 153.69–192.69 m.
Do not report any of these lengths as observed rider distance, access-link
measurements or a navigation recommendation.

All 960 common simulated parents were retained (160 per seed and direction;
same parent population across the variants and prior seed roots). We used
the previously fixed fusion estimator and calibration, ran each matched
straight control and repeated the invariant endpoint and position-only checks.
Mean interval full width under the informative proxy was 3.82 m, fixed
across mask arms. The run took 31 s on one cloud CPU thread.

| Direction / shift sign | Coverage sync minus shift for 0/0 reconstruction | Range of point estimates across nine variants |
|---|---:|---:|
| 14→4, left | −3.13 pp | −5.16 to +0.57 pp |
| 14→4, right | +0.67 pp | −1.08 to +1.17 pp |
| 4→14, left | −0.52 pp | −3.28 to +0.94 pp |
| 4→14, right | +3.46 pp | +1.29 to +4.42 pp |

For 14→4 and the left shift, one variant moves the contrast from **−3.13 pp
to +0.57 pp**. The matched change is **+3.70 pp**, with descriptive
95% bootstrap interval **[+1.30, +6.09] pp**. It exceeds the predefined 1 pp
sensitivity marker in this simulator. This does not establish a positive
sync-minus-shift effect for that variant; its interval includes zero.
The narrowest/lateral case was not selected as a preferred path. These are
descriptive comparisons across a sensitivity grid, not multiplicity-adjusted
tests or field effects.

The null proxy is weaker across this grid: the largest absolute **change
from the 0/0 estimate** is 0.96 pp across directions and signs. In contrast,
the informative proxy has changes above 1 pp in all four direction/sign
cells. Consequently the reconstruction is useful as a clearly flagged
stress test, not as a primary Shanghai effect estimate with one hand-drawn route.

```sh
python -m scripts.shanghai_repair --raw ../raw/west_nanjing_road.xml \
  --out results/shanghai_repair_geometry.json --download
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m scripts.shanghai_repair_pilot \
  --geometry results/shanghai_repair_geometry.json --out results/shanghai_repair_pilot.json
```

The committed fixture fixes the original map snapshot for replay. See the
[machine-readable outputs](../results/shanghai_repair_pilot.json) for all arms,
matched straight controls, paired bounds and null results.
Geometry credit: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright),
ODbL 1.0; photos used only as separately attributed reference.
