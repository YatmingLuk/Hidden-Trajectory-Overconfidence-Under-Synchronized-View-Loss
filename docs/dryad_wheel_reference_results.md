# Dryad walking: wheel distance reference audit

**Status: technical support found, independent participant-specific score
not run.** This is a scalar along-path target, not a 2D midpoint or a metro
transfer. Source: [Dryad v6](https://datadryad.org/dataset/doi:10.5061/dryad.n2z34tn5q);
frozen gates: [DWR1](dryad_wheel_reference_protocol.md).

| Gate | Tracks | People |
|---|---:|---:|
| Continuous designation and a parseable finite wheel export | 35 | 5 |
| Strictly increasing timestamps and exact one-metre steps | 16 | 5 |
| Both-view prior clock admission, irrespective of wheel quality | 17 | 4 |
| Prior clock admission and strict wheel increments | 6 | 4 |
| Above with no detected shared wheel sequence | 3 | 1 |
| Verified individual wheel assignment and independent cross-clock evidence | 0 | 0 |

Nineteen exports failed strict distance monotonicity. One component consists
of four exactly copied time/distance sequences, spanning four people (six
exact cross-person pairs, no additional near-only pairs under the declared
screen). The source explicitly allows assigning one wheel recording to
several nearby walkers. It does not provide an individually verified wheel
assignment and independent clock-alignment record in the checked inputs.
This is not evidence that every unmatched trace was shared or misaligned.

Under the documented signal-start hypothesis and prior phone clock gate,
six tracks yielded 137 disjoint 24 s windows. Of these, 119 had both views
at the target cell and at least one exact-budget positive acceleration
exchange. Of the 119, 112 also had wheel reference brackets at start,
center, and end; 102 of these 112 supported both earlier and later offsets.
111 of the 112 still had all three brackets under both one-second clock
perturbations. Of the 112 nominal technical windows, only 85 (one person)
remained after dropping all traces in the detected duplicate component.
Every nominal valid midpoint bracket (129 windows before mask eligibility)
was one metre wide; every center-minus-start bracket was two metres wide.
These are discretization brackets conditional on clock and monotonicity,
not certified accuracy bounds.

No phone chord was treated as wheel distance. No reference-derived model
input, learned calibration, prediction coverage, or performance estimate
was computed. No per-record identifiers, positions, or traces are published.

## Reproduction

Download the version 325529 envelope using the Dryad API. Outer ZIP
metadata can differ across requests; verify the immutable `Data.zip`
and `README.md` members against the hashes enforced by the audit script.

```sh
python -m scripts.dryad_wheel_reference /path/Data.zip /path/README.md /tmp/dwr.json
cmp /tmp/dwr.json results/dryad_wheel_reference.json
python -m unittest discover -s tests
```

45 checks passed and the aggregate file was byte-identical on replay.
