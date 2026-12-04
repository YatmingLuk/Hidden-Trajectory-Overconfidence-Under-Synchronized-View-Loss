# D05: endpoint and clock sensitivity before a first scored walk

**Decision from D04 and F15.** A route registry identifies the street
interfaces; a same-run record supplies their crossing times and positions.
F15 showed that the endpoint frame can materially change a target label.
D05 tests the distinct possibility that an endpoint decision can also
change which synchronized-versus-shifted comparisons exist. The inputs
here are invented, the predictor is a fixed transparent test function,
and none of these numbers is an estimate of a real effect, F09 model
performance, or field uncertainty.

Run from the repository root:

```sh
python -m scripts.pmsd_endpoint_branch_fixture --out results/pmsd_endpoint_branch_fixture.json
python -m pytest -q
```

The fixture sends timestamped observations through the existing
`pmsd.design` integer grid, common-target block, raw deletion and occupied
cell budget, positive exchange, and mask-before-payload code. It
separately records each branch's own support and its intersection with
the nominal support, without filling a rejected offset. The B value
reduction and predictor are intentionally simple and not the F09 model.
The base is one 24 s walk with a 1 s grid, a 10-cell block and one absent
B observation. The 0.5 s perturbation and 0.20 m reference change are
stress-test parameters, not thresholds or measured errors.

| Perturbation | Verified consequence | What to do in a measured replay |
| --- | --- | --- |
| Independent midpoint label only; unchanged time, frame, and inputs | Label moves +0.20 m; payloads/support exactly unchanged | Only rescore the existing predictions. |
| Same rigid map transform and time-origin translation applied consistently | Physical label and support invariant; floating point difference below 1e−12 on this fixture | Do not model a common change of units' origins as independent error. This tolerance is a fixture assertion, not a general cache rule. |
| +0.5 s relative alignment of both street events to the fixed phone/reference clock; same physical lines and endpoint coordinates | Duration stays 24 s but midpoint query shifts 12→12.5 s. The +1 s paired shift fails the equal budget after rebinning; four earlier shifts survive. Even in a shared arm, the input changes. For the sync witness, the re-forward/rescore gives 0.2132 m absolute error and interval hit; stale prediction/rescore gives 0.3506 m and a miss. | Recompute target, grid, support, and predictions with frozen weights and adjustment. Do not report a later-side contrast for this branch. |
| Move the entry line physically +0.5 m forward along its normal | The observed walk crosses 0.5 s later, the exit is unchanged, the midpoint moves 0.25 s, and the hidden target cell changes 12→11. Offset IDs happen to stay the same but masking and retained input differ. | Propagate the linked time AND position change, then regenerate masks and re-forward, even when offset IDs match. |

With a locally straight line and a transverse crossing, the first-order
time shift from moving the line along its oriented normal is the normal
displacement divided by the walker's normal velocity. This local
linearization is not reliable for pauses, grazing, or multiple crossings;
keep actual observed crossing brackets and unresolved candidate events
rather than applying universal timing jitter. A shared relative
clock offset cancels in duration but not reference alignment. Clock drift
can affect both. A common timestamp translation for the entire system
changes neither. Model these as shared (site/clock mapping) versus
individual (crossing localization) sources, preserving dependence when
they act jointly ([JCGM VIM, §2.31](https://jcgm.bipm.org/vim/en/2.31.html)).
Common independently documented alignment events can help fit offset and
drift with separate residual checks when available; no requirement for
particular devices or exactly three events is added. See [Michel and
Stanford's physical synchronization example](https://www.nist.gov/publications/synchronizing-multimodal-data-streams-acquired-using-commodity-hardware).

Before scoring an actual trip, fix the dated directed line registry and
bind both crossing observations, native A and B, and independent
time-linked midpoint to the same traversal. Predeclare admissible
uncertainty branches from that evidence, not from whether a score looks
good. Hold the A mask fixed within each paired comparison. Record each
branch's own support, and compare branches on common trip and signed
offset keys where that comparison is possible. No score is implied
for unsupported signs. A true output-only perturbation can reuse
predictions only if the inputs, byte-level representation or established
equivalence, score coordinate frame, and model/adjustment are unchanged.
This fixture is a regression witness, not a field packet adapter,
endpoint estimator, bound over all errors, or new field admission test.
D04's source exclusions and the zero formal scored trips are unchanged.

[Machine-readable scores and budgets](../results/pmsd_endpoint_branch_fixture.json) ·
[Fixture script](../scripts/pmsd_endpoint_branch_fixture.py) ·
[Findings ledger](FINDINGS.md).
