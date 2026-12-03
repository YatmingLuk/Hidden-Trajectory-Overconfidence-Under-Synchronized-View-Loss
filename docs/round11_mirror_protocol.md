# Round 11: distinguish physical excerpt selection from traversal orientation

This pre-score setup tests a confound in the earlier synthetic map pilot; it
does not estimate direction effects for real station users. Reuse the same
two fixed OSM street shapes and same-length straight controls. Preserve the
24 s horizon and the exact 10-record/10-cell mask budget for each view.
Do **not** reinterpret earlier direction differences as causal.

1. Geometry-only sanity control. At constant synthetic 1.3 m/s, give the
   old 65 m terminal reserve to each direction independently; evaluate quantiles
   of true absolute midpoint deviation from chord/2. Then draw the physical
   excerpt only where both directions pass that reservation rule and reverse
   its exact locations. With identical excerpts the signed residuals must
   negate, with zero absolute geometry discrepancy. This test has no mask,
   observations, learned model or field timing claim.
2. Adapt observation clocks explicitly. The Round 07 forward increment
   maps to cell 23−j, while position points map to 24−j. In this **new**
   controlled setup use the direction-invariant centered speed magnitude
   (adjacent synthetic increments averaged at integer time j), and the
   symmetric interior domain j=2..22 for both views. Use identical realized
   position and speed noise, reflected by 24−j. Preserve oriented,
   exact exposed endpoints. Reflect the full A and B masks, including the
   aligned sync block. With an even-length block the reflected block need
   not equal the original one. Enumerate every legal forward offset and
   construct its exact reflected counterpart (observations and mask),
   assert independently obtained reverse legal masks match bijectively,
   never compare nominal signs without relabeling them.
3. Freeze two test support choices for every latent draw. A 24-second
   synthetic walk covers d metres along a path of length L. Forward's
   old starts are Uniform[0,L−65]; the old reverse walk, mapped back
   to forward arc coordinates, has starts Uniform[65−d,L−d].
   For the **old-support diagnostic** couple these two uniforms by the
   same rank and reuse the synthetic speed/noise draw, but record that
   physical excerpts differ. For the **paired diagnostic** use one
   excerpt of the intersection for both orientations. Apply exactly
   the same feature/mask logic to both. Control matched straights.
4. Same ridge recipe and nominal split-conformal pooled width, refit on
   independent procedural routes with the new timestamp domain. No
   test geometry used in training or calibration. Three roots 701–703;
   256 attempted fit and 192 calibration parents per root, one fold-fixed
   mask per parent, alternating orientations within sign. Use 160 attempted
   common test parents per seed per site (pair of orientations, both support
   choices and both worlds reuse draws). Reject a parent from both support
   choices and both geometries of that site if any needed chord is <2 m.
   Report the endpoint-only negative control, the ordinary fused ridge,
   and a separately labeled exactly equivariant control averaging the
   model's signed residual on the view and the negative of that on its
   legitimately reflected input. Calibrate each prediction rule using its
   own independent procedural calibration residuals. Score all paired mask
   correspondences, label groups by *forward* signed offset; forward and
   reverse positions for a pair share the same physical orientation-free
   evidence only in the paired support configuration.
5. Primary reported directional statistic: forward-minus-reverse
   difference in sync-minus-shift coverage (left/right in forward labels),
   with seed-stratified 2,000-parent paired bootstrap. Also report absolute
   arm coverage, interval widths, MAE, interval score, and direction
   differences on the common support, the straight reference and null
   sensor world. Paired reflected point estimates/targets for the
   symmetrized rule must be identical in residual magnitude within 1e−12;
   this is a design sanity control, not evidence of superior field coverage.
   No multiplicity correction, orientation-causal claim for the earlier
   experiment, or selection of result based on significance.
