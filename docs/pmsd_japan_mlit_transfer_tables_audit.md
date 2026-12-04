# Japan MLIT Metropolitan Transportation Census: transfer-table audit

2026-12-04, original public workbooks read on the cloud with Python openpyxl/xlrd. Case-sensitive words in filenames are not used for admission. The motivating question was whether the release contains separate, repeated street-stage stop-watch records, not merely total transfer durations.

- [2015 release index](https://www.mlit.go.jp/sogoseisaku/transport/sosei_transport_tk_000035.html): files 001179216 and 001179217 carry one minutes field per pattern per time stratum; files 001179232 and 001179233 aggregate 86 station labels each; the pattern crosswalk 001179235 carries the station, departure and arrival lines/directions/platform numbers. Both case anchors (Kuramae / 蔵前 and Hongo-sanchome / 本郷三丁目, with common numeric/orthographic variants screened) are absent from these examined Tokyo tables. There are 261 numeric peak and 326 numeric off-peak directed patterns; all 261 peak IDs have a numeric off-peak entry and match the crosswalk (326 IDs). Those are **paired time-stratum summaries**, not 261 repeated walks. Akitsu/Shin-Akitsu rows are real data but differently named railway stations, so not substitute cases.
- [2010 Tokyo workbook](https://www.mlit.go.jp/common/001181693.xls): three sheets, respectively rail, bus→rail, rail→bus. Sheets have 23/27/27 rows including headers; their headers identify counts of route patterns, mean time and mean movement distance at the terminal level. Neither case anchor occurs in the sheets screened.
- [2005–06 survey methods and form](https://www.mlit.go.jp/sogoseisaku/kotu_census10/17syutokenn.pdf#page=246): stopwatch timing from platform center to platform center, with separate components in the blank field form; the plan contains no filled sheets. A documented method for recording a component is not a public archive of actual per-walk components. Separate terminal-list entries or peak ridership at Kuramae do not show that qualifying outdoor walks were timed.
- No public per-walk street-stage record or independent midpoint paired to native position and inertial streams was observed. Formal admission remains zero. This did not require paid API use.

SHA-256 for the exact workbooks inspected:

| File | SHA-256 |
| --- | --- |
| 001179216.xlsx | 4678a6054f6e8489bb01566594239a071a0985652b3f356a3627aeb3b868b3b6 |
| 001179217.xlsx | 07179dbda84a299c783429e925f90b82bc131b80a765d7733681345eb7efd905 |
| 001179232.xlsx | 233d65b6a69db775d17755066ca8a0302d9ee534be55e968bd198339cc4466a1 |
| 001179233.xlsx | a42e7c95dd216fcfdb93e6fc8f0a04f6935dc4dc05ffd38dd9a668c5d61be226 |
| 001179235.xlsx | f8804cac03a2b4e0d63a6019e0bb2b3980f3b22821a3dcea63c1bab6a2c291b0 |
| 001181693.xls | a9a35a6d1967b235962d28ccbaf5c0fccb61ff315c5ce5f1559464cbc5560cac |

Reproduce: read cached cell values; drop the first two rows of the time tables (and one of the crosswalk), normalize first column to a stripped string of digits, require a numeric value in column two of the two time tables, assert unique IDs, and intersect the ID sets. Do not count special footer rows or text-valued missing-time sentinels.
