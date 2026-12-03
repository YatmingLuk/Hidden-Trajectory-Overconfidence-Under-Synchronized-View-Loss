# Round 09 frozen analytic information comparator

Hold the existing exact PMSD mask and 24 one-second context. This is a
geometry-free linear Gaussian construction and does **not** model a subway
route or real inertial sensor. Let latent increment vector z (24 elements)
have covariance before conditioning K_ij = (0.45 m)^2 rho^|i-j|, with
rho = −0.4, 0 or +0.7. Condition on sum(z)=0 so both residual endpoints
are exact. Target y is sum of increments 0 through 11. In cell j, view A
is sum(z[0:j]) plus independent 0.8 m Gaussian noise. Informative view B
is z[j] plus independent Gaussian noise; it is measured over [j,j+1),
not an extra observation of y. In the null world B comes from an independent
bridge with the same latent/noise distribution and is no less autocorrelated
than in the informative world; noise remains independent across views.
Fixed endpoint chord/2, subtracted by the residual construction, can be
added back without changing any scores.

Predeclared B reliability profiles:
1. Uniform noise with SD 0.5 m per one-second increment.
2. A deliberately adversarial heterogeneous control: SD 8 m in the cells
   of the fixed A hole and 0.1 m outside it, in every arm. This tests whether
   equal record counts guarantee the ordering when the swapped cells have
   unequal precision. This profile is not fitted and is not a field assumption.

The existing mask provides one sample per interior cell, a 10-cell fixed
position hole and exactly matched auxiliary hole of 10 cells. The target
cell is removed in both in every arm. Fit nothing to test or simulate
any natural dropout. Condition on just the retained values using the
Gaussian conditional mean and variance. For each arm report conditional
variance, information in bits about y, expected MAE and proper interval
score, and two distinct 90% interval designs with the **same posterior center**:
- oracle half-width z_0.95 times that arm's posterior SD;
- one half-width obtained from the exact mixture of residual distributions,
  with 1/3 mass on sync and on each sign group, equal weights within sign.
  The mixed width is a population control, not finite-sample calibration.

Check against an alternate Gaussian precision update on the constrained
subspace; compare 200,000 truth and observation draws per rho/noise
condition with frozen seed 2026120901, shared across arms; the null view
uses an independent increment draw. Require posterior variance agreement
within 1e−10 m², empirical absolute coverage discrepancy less than 0.006
and per-arm expected-MAE discrepancy less than 2%. Exact null contrast
and no hidden-coordinate design rows are invariants. Summarize left/right
by averages over supported offsets rather than treating them as independent.
No effect-size ranking across real sources or claim of universal direction.
