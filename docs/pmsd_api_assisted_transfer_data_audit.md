# API-assisted public transfer-data verification

**No confirmed qualifying public dataset as of this pass.** The test requires
three co-recorded components on one documented mandatory street interchange:
independently timed street boundaries, original location and inertial
observations, and an independently acquired 2D position reference near the
midpoint. Street entry and exit define the scoring time; maps and whole
transfer averages are not time events. Station name, directed line pair,
and measured operating date must also qualify. No candidate was promoted on
the basis of the API answer alone.

## Primary-source confirmations

| Candidate | Verified result and admission decision |
|---|---|
| [Hyuga et al. Tokyo subway barometer data](https://www.gtfs.jp/niya_net/opendata-subway.html) | The linked ZIP downloaded successfully: 2,187,333 bytes, SHA-256 `8a388cb447e0b167c07c00dbb69db13e64bd9f29efcf679c4c914185462fd12f`. A CRC-checked inspection found 30 actual CSV files in five recording-group folders and 68,272 rows. All had the same 23 columns: geolocation, barometer, and onboard train/station tags; no accelerometer/gyroscope fields or independent street-boundary/position reference. Authors permit research reuse with attribution. The observations are from the train, not a qualifying transfer. |
| [Japan MLIT Yokosuka network survey, pp. 8–10](https://www.mlit.go.jp/sogoseisaku/soukou/content/001873814.pdf#page=10) | Fourteen Pixel 7 walking sequences were collected on one date in Yokosuka. The centimetric point-cloud positioning shown in the same table instead describes a different robot campaign in Kawasaki. The primary report does **not** show a centimetric independent reference measured alongside the phone walk. No raw IMU or qualifying same-trip transfer archive found. |
| [Japan MLIT Hongo project, p. 12](https://www.mlit.go.jp/common/001123136.pdf#page=12) | Published pedestrian network geometry and facilities near Hongo-sanchome, not timed participant observations. |
| [Ricoh / MLIT Tokyo Station positioning pilot, pp. 5–7](https://www.mlit.go.jp/common/001080785.pdf#page=6) | The team compared a phone trajectory with video of actual movement. It was a basement pedestrian corridor using beacons and pedestrian dead reckoning. This public report is not a data deposit, and the route is not a mandatory outdoor transfer. |
| [Wuhan University GNSS/IMU prototype, §3](https://ch.whu.edu.cn/article/doi/10.13203/j.whugis20210310?viewType=HTML) | Native phone GNSS and micro-IMU, with separately surveyed external RTK reference points in the outdoor test. The documented outdoor site is the university sports field and surrounding roads, not a metro transfer. The journal landing page exposes no supplementary dataset. |
| [Korean national movement routes](https://www.data.go.kr/data/15130556/fileData.do) and [Seoul S-DoT](https://data.seoul.go.kr/dataList/OA-15964/S/1/datasetView.do) | Step-by-step routing metadata or aggregate pedestrian counts, not individual sensor co-recordings. Not historical Noryangjin reference. |
| [Additional physical-trajectory benchmark: Mobile-GVIO](https://zenodo.org/records/20525157) | Public handset sensors and a separate LiDAR-IMU reference rig; generic indoor/outdoor recordings, not documented street-transfer runs. Prior bounded release check remains separate. |

This investigation did not use identifiable rider records or join traces
from different individuals. No models were retrained. The absence is scoped
to verified releases and is not a claim that no relevant records exist.

## High-reasoning candidate cross-check

The deeper pass suggested EgoTraj as a possible independent reference. The [author paper, §3.1](https://arxiv.org/html/2605.19004v1#S3.SS1) and [actual release](https://huggingface.co/datasets/AhmadYehia/EgoTraj) resolve that question: the 75 participants walked outdoor-only waypoint routes, and the headset poses were recorded from its own visual-inertial SLAM. The dataset does not publish the same traversals with separately joined raw phone GNSS and inertial logs or documented fare-gate street transfers. Do not classify its pose output as an independent measurement for the proposed inputs. For [SHL](https://www.sussex.ac.uk/strc/research/wearable/locomotion-transportation), our supplementary primary-source recheck confirmed that the wearable camera did capture one image every 30 seconds to help annotate mode labels. This does not establish a calibrated independent midpoint or timed street boundaries in the released data. These are specific provenance limits, not a negative model result.

## Search execution and truncation controls

Seven Responses API requests were sent from an already configured Windows PowerShell environment. The first two returned incomplete; they are not counted as full source reviews. The next four completed, followed by one deeper high-effort run with explicit disabled input truncation and a 30,000 output-token maximum. That last run returned `completed` with no incomplete reason, 43,087 input tokens and 23,090 output tokens (19,072 reasoning tokens). Source URL counts returned by individual responses are not unique across responses and are not evidence of primary-source verification. The sanitized API usage is stored separately. Public prompt text only; no raw traveler data/credentials were sent or published. No verified account invoice was used.

For future high-reasoning runs, use a 50,000 output-token allotment per the requested preference, disable automatic input truncation, leave context headroom for retrieved content, save the complete response separately from terminal rendering, and check `status` plus `incomplete_details` before interpreting a result. Do not lower reasoning to fit the answer, and do not re-run the same completed search solely to increase its cap. The current [model limits](https://developers.openai.com/api/docs/models/gpt-5-mini) and [Responses API fields](https://developers.openai.com/api/reference/resources/responses/methods/create) describe the distinction between context, actual output, and cap.
