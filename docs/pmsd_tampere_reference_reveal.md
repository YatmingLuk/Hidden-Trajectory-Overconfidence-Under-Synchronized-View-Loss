# F28: IdeaSpark S8 measured flank reveal on frozen native models

**Question.** F27 found that changing interval width can flatten
measured coverage contrasts while point estimates remain fixed. The
English IdeaSpark and technical detail specify a separate S8 test:
does the frozen median benefit when it receives known, nearby evidence?
Use the same scored midpoint and predictors, not a new threshold or
calibration rule.

## Design

On the common Q=1 [F27 support](pmsd_tampere_sequence_replay.md) in
Tampere, select the nearest eligible inner-mask cell strictly before
and strictly after the hidden scoring cell. Within each chosen cell
select the Q=1 rover measurement nearest the midpoint time, breaking
ties by source row index. Keep the model's original phone endpoint
chord, express the two measurements as time-detrended along-chord
position residuals, and use the existing cell aggregation. The rover
measurements are independent of the model's phone inputs and are from
the same reference system as the target. The middle cell stays hidden
in both streams; the inertial inputs and all other position cells
remain byte-identical to the exact synchronized baseline. Unsupported
windows stay in the denominator but do not contribute to scores.

Regenerate the six full-model states from the 28 Vienna fit windows
and compare each state digest to F27 before scoring. Hold the
predictive median fixed with respect to any interval padding; the test
compares medians before versus after adding the two inputs, with no
refit. Compare MAE and paired improved/worse counts by walk and phone.
For scale, separately compare endpoint-chord interpolation to simple
linear interpolation from exactly the two selected flank observations.
This geometric comparison measures the quality of the local evidence
under the same reference/frame; it is not a new neural prediction arm
or an oracle independent of the shared rover acquisition. The reveal
is outside the equal-budget primary arms and never enters training,
calibration or model selection.

## Observed

For both phones, 29/33 S3 and 11/13 S4 physical windows have both
eligible flanks; five rejected windows lack the later flank, and one
S3 window lacks both. The median selected separation is one second
on each side. All state hashes and supported-window checks matched.

| Walk / phone | Eligible physical windows | MAE decrease across six frozen fits | Local linear MAE |
| --- | ---: | ---: | ---: |
| S3 / Pixel | 29 | 7.0–42.2 cm | 2.7 cm |
| S3 / OnePlus | 29 | 13.9–75.6 cm | 2.9 cm |
| S4 / Pixel | 11 | 1.6–15.8 cm | 5.2 cm |
| S4 / OnePlus | 11 | 4.2–21.7 cm | 5.2 cm |

All 24 fit-by-panel means improved. Of 480 repeated fit/window/device
comparisons, 411 improved and 69 worsened (absolute-error tie tolerance
1 micrometre). These comparisons repeat models and devices on the same
two walks, so the count describes paired scores rather than a sample
size for inference. In the strongest panel/fit the MAE falls from
6.24 m to 5.48 m. Linear interpolation of the selected rover positions
gives much lower within-reference residuals: from 1.91–7.32 m with the
endpoint chord to 0.027–0.052 m. Its closeness is descriptive of local
interpolation on this same rover system, including shared reference
error. The key model result is a consistently helpful but modest median
response to the measured local signal on these two acquisitions.

Next use S5 to test redistribution of the same total native observation
budget. Unlike this positive control it adds no reference inputs.

```sh
# Reuse the verified F27 Vienna and Tampere source directories.
python -m scripts.pmsd_tampere_reference_reveal \
  --vienna ../data/vienna --tampere ../data/tampere \
  > /tmp/pmsd_tampere_reference_reveal.json
python -m unittest discover -s tests -q
```

[Aggregate scores and support](../results/pmsd_tampere_reference_reveal.json).
