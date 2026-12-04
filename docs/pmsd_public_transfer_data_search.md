# Strict public transfer-data search (2026-12-04)

**No admissible public source found in this search.** This is not evidence
that no qualifying recordings exist. This search deliberately did not
count unrestricted ordinary walking, aggregate trip times, inferred
pedestrian routes, or a station video as if they were matched sensor logs.

An admissible source needs the same sufficient units from the same actual
trip: same-name directional interline change that obligatorily leaves the
fare-paid area, walks an outdoor public street, and re-enters; independently
timed street entry and exit, both original position and inertial observations
on that matched trip, and an independent aligned midpoint reference with
flank support. People and dates must support independently grouped source
training/calibration/holdout and frozen target-site evaluation. Verified
listener status is an additional gate only for the natural-gap branch.

## Operating evidence versus actual scored trajectories

* **Shanghai West Nanjing Road, Line 12 → Line 2:** the
  [Jing'an archive](https://www.jingan.gov.cn/rmtzx/003008/003008003/20151106/6f5741d1-68d0-4262-ab9b-c7d3a463ccea.html)
  documents the street path via Wujiang Road, and one reported walk
  from Exit 14 to Exit 4. The [2026 permit](https://www.shanghai.gov.cn/nw15343/20260703/34ae6a8618fa447082256b5f2d1873ab.html)
  does not establish opening of an indoor replacement. Neither source
  supplies repeated raw street entry/exit events, directional time strata,
  matching phone streams, or an independent position reference.
* **Tokyo Kuramae, Asakusa/Oedo:** the operator's
  [station page](https://www.kotsu.metro.tokyo.jp/subway/stations/kuramae.html)
  and [official consultation response, p. 4 item 50](https://www.kotsu.metro.tokyo.jp/pickup_information/news/pdf/2025/sub_p_2025032811970_h_01.pdf#page=4)
  corroborate surface transfer geometry. No same-trip dataset was found.
* **Guangzhou Wuyangcun, Lines 5/10:** [dated evidence of temporary surface
  operation and construction](https://huacheng.gz-cmc.com/pages/2026/05/08/1ce94bde016e40eb91d1e10a4d0dc43c.html);
  opening of a replacement passage on a candidate measurement date must be
  checked separately. Press transfer durations do not identify individual
  synchronized street events or trajectories.
* **Seoul Noryangjin, Lines 1/9:** the [city notice](https://news.seoul.go.kr/citybuild/archives/229570)
  confirms this as historical only, before the indoor link opened on
  October 31, 2015. The [city transfer time table](https://data.seoul.go.kr/dataList/OA-13290/F/1/datasetView.do)
  uses time based on a 1.2 m/s walking speed, not repeated raw observed street
  events. This table, subsequent station data, and before/after aggregate
  time summaries cannot recreate the historical recordings.

## Dataset candidates kept separate

| Source | Verified useful feature | Decisive missing item or mismatch |
|---|---|---|
| [Nantes IPIN 2022 Track 4](https://doi.org/10.5281/zenodo.10497364) | Public CC BY 4.0. Archive includes two scoring log files plus RINEX navigation and documented position/IMU frames, and two checked nominal 60 Hz AWINDA reference exports. | [Organizers' paper](https://doi.org/10.1109/JISPIN.2024.3355840) says one collection date, two scoring trials, mostly indoors in a railway station. It is not a documented mandatory outdoor same-name metro change; street-event labels and required independent grouping are absent. Physically separate instrumentation is documented, but this audit does not certify synchronization/position precision or input validity. |
| [IPIN 2022 Track 3](https://doi.org/10.5281/zenodo.7612915) | Separate public CC BY 4.0 smartphone sensor dataset, not Track 4. | [Technical annex](https://evaal.aaloa.org/files/2022/Track-3_TA-2022.pdf) provides landmark-triggered reference points; cannot combine them with Track 4's Nantes logs as same-trip labels. |
| [Hong Kong PedROAM](https://github.com/IPNL-POLYU/PedROAM-Dataset) | Original release describes raw handset GNSS/motion, linked person-level separately acquired references, and seven sessions. Closest candidate on sensor modality for an external urban-walking check. | Author code/data terms remain pending on the checked release. No documented qualifying transfer/event cohort. Not admitted or downloaded. |
| [ADVIO](https://github.com/AaltoVision/ADVIO) | Open pedestrian visual/inertial recordings include subway settings. | Author documentation constructs reference poses from IMU and known positional fixes. Not automatically independent of those inertial inputs. Neither paired street transfer anchors nor the required source/target split was established. |
| [SHL and Dryad prior checks](dryad_walking_gaps_results.md) | Released observation-availability evidence, not just route maps. | No same-trip street boundary, independent position, and verified two-listener support for the natural-gap denominator. |
| [THÖR-MAGNI audit](thor_magni_availability_results.md) | Separate motion capture and a public 581-frame LiDAR example. | Robot cameras not in public release; one public LiDAR take cannot provide independent splits. |

## Verification record

Searched English, Chinese, Japanese, and Korean terms for directed street
transfer, repeated timing, navigation sensor streams, and independently
measured reference trajectories. Consulted operator or government sources,
author papers and the actual Zenodo release. For IPIN Track 4, the
cloud read matched HTTP 206 byte ranges, a 42-file index, and three
CRC-checked selected members, with 1,568,524 bytes retrieved in the bounded
extract. Verified the two reference exports contain 95,178 and 85,962
three-column numeric rows. Row count is not a trip denominator. Raw files
and person/position records are not published here. No terminal API call
was made; a cloud key was not configured and the public-source checks did
not require creating one.

```sh
python -m scripts.ipin_rail_reference_preflight /private/cloud/scratch
```

A postprocessed railway reference is useful for an auxiliary clock/mask
stress check if separately approved and scientifically needed, not a
replacement for the field hypothesis. The next information that would
actually change admission is a public release with linked original
sensor logs, explicit matched street endpoints, and independent midpoint
reference data on a verified operating configuration.
