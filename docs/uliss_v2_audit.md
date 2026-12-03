# Round 03: real-data feasibility without training or site claims
Source: Fu, Hanyuan, [Pedestrian inertial navigation dataset with wearable sensor, V2](https://doi.org/10.57745/ZCBIIB), Etalab Open Licence 2.0. The archive matched the source's 27,082,056 bytes and MD5 58f6ec6c40cc9feaf3b43d8bdea14184; SHA-256 4c8915b835707ba70c412241ecba212f80e595316d53f2593e94c823dedfcab1. The input is six traversals by two participants in Europe, not metro transfers. No raw sensor files or coordinate rows are committed.

## Measured results
| Window / grid | Scanned windows | Candidate after midpoint availability and chord filter | At least one valid shift | Both signs | Exact sparse arms |
|---|---:|---:|---:|---:|---:|
| 24 s / 1 s | 62 | 58 | 56 | 49 | 56 |
| 48 s / 1 s | 30 | 29 | 29 | 28 | 29 |
| 24 s / 2 s | 62 | 58 | 51 | 46 | 0 |

The third configuration has no sparse masks under the frozen no-extra-shared-cells rule:
after locking the midpoint, the requested total occupied deletions exceed the available
distinct non-target cells. It is not an infeasibility of the continuous contrast. The same tracks
and some coincident windows recur across configurations; do not add denominators.
Median spacing of **checksum-verified, valid NAV-PVT** fixes was 1 s on each track, unlike the
device-rate statement (5 Hz); the audit does not infer the actual rate of other message types.
Median accelerometer interval measured approximately 5 ms. Duplicate or invalid position records
were excluded and are not imputed. The first 40 s of *joint temporal overlap* were dropped as a
conservative startup screen, not identified with the source's annotated static event.

Reference rows are estimated foot positions, not certified handset positions; a bounded
interpolation bracket (0.5 s) is an ingest screen, not a localization-error certification.
The audit uses reference-derived endpoints only to screen chord length; the field score must
establish independent target quality and a real shared-visible-endpoint contract first. No
inference from callbacks about verified logger uptime. Two participant groups cannot
supply three mutually disjoint participant splits; no neural result on ULISS reported.

## Reproduce
```sh
curl --fail --location --max-time 320 https://entrepot.recherche.data.gouv.fr/api/access/datafile/163262 -o /tmp/uliss-v2.7z
python scripts/extract_uliss.py /tmp/uliss-v2.7z /tmp/uliss-v2-checked
python -m pmsd.uliss --root /tmp/uliss-v2-checked --archive /tmp/uliss-v2.7z --out /tmp/uliss-v2-result.json
```
Requires NumPy and py7zr 1.0.0. Exact counting is bounded by a preregisterable implementation
cap rather than backed off to a greedy draw.
