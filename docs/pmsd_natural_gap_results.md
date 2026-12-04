# Natural-gap gate: constructed S3/S8 replay results

**Software qualification only.** The code checks whether a jointly empty
interval was observed while both listeners were independently verifiable
as active. This is the natural-log branch validating the relevance of
the primary controlled PMSD intervention, not another estimator for the
paired neural contrast or a field prevalence estimate.

The replay uses separate logical clocks, listener boot/session and
sequenced status logs, supervisor challenges and matching receipts,
health flags, and original callback lists. The explicit log completeness
flag distinguishes a known-empty record from an unavailable/truncated
export. Upstream must certify original log provenance and completeness,
challenge integrity, the clock error bounds, registration and write
semantics, and route/reference event matching. The code cannot certify
real logger correctness from two callback lists.

| Fixture outcome | Trips |
|---|---:|
| Assessed: aligned overlap | 2 |
| Assessed: endpoint censored | 1 |
| Assessed: confirmed unaligned overlap | 2 |
| Assessed: no positive-duration street overlap | 2 |
| Unassessable | 16 |
| Total deliberately constructed test cases | 23 |

The five overlapping fixtures contain six distinct runs (two aligned,
one censored, three unaligned). The overlap indicator uses the measured
street interval **before** checking whether run endpoints can be closed.
An apparent end close to street entry remains censored when status
evidence stops before the adjacent observed cell, even if a callback
exists near it. Empty cells merely touching street entry/exit do not
count as overlap. Status loss at one listener, unusable clocks,
registration/write failures, report sequencing gaps, missed/late/wrong
acknowledgements, a documented stop/restart, missing street events, and
an incomplete observation export all remain outside the assessable
denominator. Reasons can co-occur, so their totals need not sum to the
number of rejected cases. Zero denominators are preserved as undefined.

## What now limits the original claim

- **Design and methods:** matched mask path and positive/negative
  controls, source calibration weighting, the day-block/S9 scoring
  path, two synthetic learned models, and status-gate replay all ran.
  The controlled neural integration did not support the joint
  hypothesis in its constructed panel.
- **Not yet a field test:** SHL/Dryad demonstrate availability or absence
  of exported observations but do not establish both listener workers'
  verified health, independent street boundaries, and time/reference
  matching on a qualifying transfer. ULISS and Vienna provide useful
  reference/clock stress but not the qualifying source/target split.
  Nantes phone timing and THÖR-MAGNI's public dual-view support failed
  their stated admission gates.
- **Open-source admission condition:** the same directed mandatory
  outdoor transfer records must include independently timed street
  entry/exit, the original position and inertial streams, and a separately
  timed midpoint reference with flanking support. Require disjoint source
  train/calibration/holdout people and days and independent qualifying
  second-city evaluation. The natural-gap branch additionally needs
  both listeners' trustworthy status/clock/ack records; this last gate
  is not a requirement for controlled masking once the scored data are
  otherwise qualified. Neither more made-up windows nor a denser map
  fills these gaps.

```sh
python -m scripts.natural_gap_replay > /tmp/gap.json
cmp /tmp/gap.json results/pmsd_natural_gap_replay.json
python -m unittest discover -s tests
```

68 regression tests passed and a second replay matched byte-for-byte.
[Frozen replay contract](pmsd_natural_gap_protocol.md).
