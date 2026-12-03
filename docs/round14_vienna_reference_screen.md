# Round 14: use the small RTK tables to find better source intervals

The [predeclared rules](round14_reference_protocol.md) use only phase role,
reported positional quality, reference clock stability and geometry before
any further phone log is read. The goal is to improve cost and inspect
potential coverage, not to turn a reference-conditioned subset into a
representative dataset. Source: Josef Dürnberger, [TU Wien April release](https://researchdata.tuwien.at/records/y6gxm-6mg51),
CC BY 4.0. Data remained on the cloud workspace; commit metadata/provenance
and aggregate outputs only.

The source unit is an instrumented rig recording, not a distinct volunteer,
even when dates differ. This source has no verified train/calibration/test
partition disjoint by people. The date-time bracket is independent of
sensor geometry; reported CQ2D is not a verified error bound. Neither
noisy reference timestamps nor code-only windows are relabeled as accepted
phase-only evidence.

Rebuild the screen from the official archive:

```sh
python -m unittest discover -s tests -v
python -m scripts.vienna_reference_screen --raw ../raw/vienna/screen \
  --out results/round14_reference_screen.json --download
```

Alternative candidate, documented but not used: the [Tianjin University outdoor volunteer release](https://github.com/WirelessGroupTJU/TJU_IMU_DS)
documents separate phone GPS, IMU and professional RTK. That is closer in
subject matter than a mounted rig, but the direct public Drive byte-range
probe returned HTML, not archive bytes, and a data reuse license was not
verified. No raw Tianjin trace was read and no third party contacted. Its
published table groups GGA codes 4 and 5; a future raw-data audit must
distinguish fixed and float using the actual exporter rather than accepting
both as ground truth.

## Measured screen and phone follow-up

- The central directory enumerated **42 rig runs**, consistent with the
  release. Five lacked a processed reference/description pair, four were
  not declared kinematic, and three failed strict trajectory/quality parsing.
  Of the **30 parsed kinematic runs**, 14 met the frozen candidate gate and
  16 did not. The 14 include 1 from December 16, 5 from December 18 and 8 from
  January 15. Across them, 122 non-overlapping reference-only windows are
  stable under the ±1-second bracket checks. These are potential windows
  from rover tables, not paired sensor samples or people.
- All targeted ranges were CRC-checked. The reference screen received
  **3,271,568 archive bytes** (including the directory/tail reads); it
  did not read any phone log. The complete census records each disposition,
  including rejects. No API was called.
- Frozen selection chose dataset 33 (January 15): **21/42** stable
  reference-only windows, higher than any other size-eligible, not-yet-read
  Pixel candidate. The one additional phone fetch was 6,404,829 bytes
  including the tail. The phone and rover overlapped for only 393 s of the
  longer reference, so the reference-only counts were not realistic paired
  denominators. The phone's first GPS-provider fix agreed with the description's
  UTC value within 1 ms. Internal phone anchor residual was 3.658 ms, not a
  bound on phone/reference sync.

On the common support, **11/15** windows have exact matched masks allowing
phase or code RTK. Requiring phase plus reported CQ2D ≤ 0.10 m at the
brackets leaves **9/15**, all with both signed offsets. Eight of these nine
stay eligible under both ±1-second perturbations of the reference timestamps.
Using the phone's logged UTC instead of the event clock does not change the
strict count but lowers both-sign support from nine to eight. Thus the
reference-first gate found a better pilot without touching an entire archive,
but it still has to be followed by phone alignment and exact support checks.
We did not score model coverage or claim known person-disjoint splits.

```sh
python -m scripts.vienna_reference_followup --raw ../raw/vienna/screen \
  --screen results/round14_reference_screen.json \
  --out results/round14_reference_followup.json --download
```

[Full reference screen](../results/round14_reference_screen.json) ·
[Single selected run and exact support audit](../results/round14_reference_followup.json).
Twenty-eight regression tests passed.
