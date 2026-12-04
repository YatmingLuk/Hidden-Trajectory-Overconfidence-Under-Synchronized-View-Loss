# F15: what makes the same physical midpoint get different labels?

F14 found that changing the observed endpoint frame can flip a signed
coverage contrast with both physical sensor streams held fixed. This
follow-up decomposes the **label**, not the model's change in prediction or
coverage. Use the same 46 fixed-reference windows, rover midpoint
at the same physical time, and the two observed phone chords.

In common ENU, let r be the rover midpoint, m the average of the two
observed endpoint positions of a phone, and u its chord unit direction.
The scored residual label is u·(r−m). The Pixel-minus-OnePlus difference
equals (uP−uO)·(r−m̄) + ū·(mO−mP), with bars denoting the average of the
two phones' quantities. The two terms give direction and midpoint
translation, symmetrically, and add up in every window to within
1e−10 m. No scoring or fitting is done.

| Walk | Windows | Median absolute full label difference | Direction term, median absolute | Translation term, median absolute | Direction term larger |
| --- | ---: | ---: | ---: | ---: | ---: |
| S3 | 33 | 3.033 m | 0.110 m | 2.809 m | 4/33 |
| S4 | 13 | 1.965 m | 0.077 m | 1.570 m | 1/13 |

The terms oppose in 14/33 and 4/13 windows, so medians cannot be added.
On these records the typical difference is much more about where the
two endpoint observations place the chord midpoint than the angle at
which they project. This says what to audit in future physical tests:
report independent boundary localization and the stability of the origin,
not merely orientation or sample count. It does **not** establish that
translation alone drives the learned coverage contrast, and the rover
does not replace the phone-only input endpoints. No new transfer evidence.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_tampere_target_geometry \
  --tampere ../tampere --out results/pmsd_tampere_target_geometry.json
```

[Aggregate results](../results/pmsd_tampere_target_geometry.json) ·
[Script](../scripts/pmsd_tampere_target_geometry.py) · [Findings ledger](FINDINGS.md).
