# N2: diagnose Nantes export clocks without fitting on held-out targets

This follow-up leaves N1 and its failed strict 1 ms gate intact. It tests a
specific externally motivated alternative: GGA is UTC per NovAtel's field
specification; a GPX exporter has written GPS calendar time in a UTC-looking
tag. Use the documented +18 s GPS–UTC difference on the file's date, not a
picked alignment. Reject any sequence disagreement after that exact
conversion; no location/speed tuning or inferred year/hour correction.

* Examine the original NovAtel rover-log packet types and GPS reference
  headers with CRC, the RINEX header/epoch bounds, and the PPK project or
  summary clock settings. GPS epoch support alone confirms collection date
  and coverage, not which export applied the leap offset. Only call the
  export setting directly verified if configuration or independently timed
  position messages identify it. A missing setting stays missing.
* Keep the N1 prespecified four open-sky walks and one phone stream. Check
  phone time against Android raw receiver GPS: epoch from TimeNanos minus
  signed FullBiasNanos and BiasNanos where present; convert using the
  documented offset. Require at least 30 unique raw hardware epochs, p95
  residual <=1 s to phone UTC and median residual >=17 s without the
  UTC conversion. This check is timing-only and not a GPS-position fit.
* For a clearly labeled conditional audit on the documentation-based GGA
  clock, retain N1 startup-only 30 s matching, mobile elapsed-realtime
  agreement, common 24 s UTC grid and exact row/occupied-cell budget. Check
  +/-1 s reference support intersection and count an unconverted-export
  sensitivity separately (not a certified rival truth). Do not choose a
  clock by comparing model or midpoint scores. No model fits or scores in
  N2. Count acquisitions separately; at most one person.

Primary references: [NovAtel GPGGA](https://docs.novatel.com/OEM7/Content/Logs/GPGGA.htm),
[NovAtel receiver time](https://docs.novatel.com/OEM7/Content/Messages/Message_Time_Stamps.htm),
[USNO](https://maia.usno.navy.mil/information/eo-values),
[Android GnssClock](https://developer.android.com/reference/android/location/GnssClock).
