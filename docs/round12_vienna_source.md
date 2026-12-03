# Round 12: TU Wien smartphone and independent RTK source audit

The [November release](https://researchdata.tuwien.at/records/0g1we-dm372)
and [April release](https://researchdata.tuwien.at/records/y6gxm-6mg51) are
by Josef Denis Dürnberger / TU Wien, CC BY 4.0 according to their official
record APIs. These are survey rigs, not a passenger interchange dataset.
We inventoried ZIP central directories without reading entire archives.
Counts excluding directories: November 183 files, April 412. We downloaded
four November READMEs and the first named dataset description on each of
five April dates, with CRC-checked named ranges.

- November documentation lists bicycle, changing-vegetation, backpack,
  and top/bottom mount experiments. The bicycle set is not a walking proxy.
  The backpack case is not scored here: the record says its reference
  requires post-processing. We froze the first forest subset (dataset 08),
  one Pixel 9 Pro stream and its Leica reference, before inspecting sample
  or eligibility counts. Changing foliage and a rig are useful for an
  external sensor check, not proof of natural pedestrian or subway use.
- April's five sampled descriptions included four kinematic measurements
  and one static roof measurement. The publisher notes that one date has
  raw rover observations only, and wording about December 18 data streams
  is ambiguous alongside the presence of dated archive entries. A dated
  folder or reference file does not prove a usable paired run. The April
  trajectories and phone sensor samples were not read in this round.

## November forest 08: one real paired logging run

The extract was 6,035,185 archive bytes (2 members, including the ZIP tail).
The phone log contained 262 GPS-provider fixes and 26,691 uncalibrated
accelerometer readings. All 262 fused-provider fixes were excluded.
Anchor the inertial elapsed clock using the same phone's GPS fixes;
maximum absolute UTC-minus-elapsed anchor residual was 4.64 ms. That
residual is not an estimate of phone–rover synchronization error.

The RTK table has 239 epochs, 192 flagged fixed and 47 flagged code.
The repository description says CET. The file's September timestamp
interpreted as literal UTC+1 has **zero** overlap with the named phone
record; Vienna civil time (UTC+2 on the date in the file) overlaps all
239 reference epochs and gives a 238 s shared span. This was a choice
between two explicit timestamp conventions, using overlap rather than
coordinate error, scores or retained windows. It does not establish
subsecond accuracy. Reported horizontal reference displacement supports a
moving rig (median about 1.18 m/s), not a confirmed mode or number of people.
The source's frame and mount notes do not provide an independently tested
phone-to-rover transform or scalar target tolerance. Reference easting and
northing in metres are used internally for geometry only.

The Round 04/05 nonoverlapping 24-second, 1-second grid (10-cell hole),
30-second startup screen, 1.25-second reference bracket limit and 2 m
chord gate gave **8/8 matched device-windows** when both solution roles
were allowed, all with both offset signs. With every reference bracket
at start, midpoint and end required to use fixed RTK, only **1/8**
passes (both signs). The logger-versus-event time and ±50 ms phone tests
did not change support membership at either quality setting. Perturbing the
reference timestamp labels by either −1 or +1 second leaves 8/8 when code is
allowed and produces 3/8 fixed-quality windows; this is sensitivity,
not a proposed correction. We retained the primary declared civil-time
result and performed no fit, accuracy claim, or confidence-interval scoring.
One rig run is not an independent person/day cohort.

## Reproduce

```sh
python -m unittest discover -s tests -v
python -m scripts.vienna_inventory --record november --raw ../raw/vienna/nov --notes
python -m scripts.vienna_inventory --record april --raw ../raw/vienna/apr --notes
python -m scripts.vienna_pilot --raw ../raw/vienna/pilot --out results/round12_vienna_pilot.json --download
```

24 tests passed. [Aggregate audit and source checks](../results/round12_vienna_pilot.json).
Raw logs, timestamps and tracks are not redistributed.

## Existing evidence at a glance

- **Paired scoring infrastructure:** exact record/cell budgets, synthetic
  leakage/null controls, and orientation-safe mirrors; see [Round 11](round11_mirror_control.md).
- **Case geometry:** [Kuramae](round06_reference_and_kuramae.md),
  [Hongo and Shanghai gate](round08_route_gate.md), and
  [Shanghai reconstruction sensitivity](shanghai_repair_results.md). No passenger outcomes.
- **Synthetic mechanism and limits:** [Gaussian information versus overconfidence](round09_gaussian_oracle.md)
  and [equal-width recalibration tradeoff](round10_width_budget.md).
- **Real-source gates:** [ULISS](uliss_v2_audit.md) and [Tampere](round05_traversal_census.md)
  support two-view matched windows, with limited independent cohorts and
  reference/timing caveats. [Nantes](round06_reference_and_kuramae.md)
  lacks qualified registration. November Vienna adds a real readback with
  a clock-convention and RTK-quality gate, not a field benchmark.
