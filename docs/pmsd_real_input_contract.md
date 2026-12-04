# F08: real-input compatibility for frozen neural evaluation

## Why this follows F07

[F07](pmsd_neural_attribution.md) established that the center-only
explanation of the Gaussian bridge does not carry to the archived
synthetic neural predictions. The next decision is whether the exact R02
predictors can be meaningfully evaluated on the already matched
[ULISS](https://doi.org/10.57745/ZCBIIB) and
[Vienna](https://researchdata.tuwien.at/records/y6gxm-6mg51) recordings.
Both provide physical signals and an independent instrument reference,
not the strict metro-transfer domain.

## The 22×5 tensor is not a measurement contract

R02's A input is a signed metric residual from the endpoint chord. Its B
input is the signed longitudinal acceleration derived from the constructed
trajectory, plus simulated measurement noise. The Git tree contains
training code and saved predictions, not serialized R02 weights. Even
after reproducing and freezing those weights, a direct application would
require compatible measurements, not just equal tensor dimensions.

- **ULISS:** the release describes three-axis acceleration and
  angular-rate readings in the handheld device frame; the extracted
  `rotation.csv` is gyroscope data, not device-to-world attitude.
  The README also documents raw magnetometer and calibration material,
  so lack of a released attitude solution is not a proof that heading
  reconstruction is impossible. This run did not build or certify one.
- **Vienna:** three log files have actual `OrientationDeg` data, not
  just headers. Out of 152,906 uncalibrated accelerometer rows, 152,903
  have an exact elapsed-timestamp match and all have a match within 50 ms.
  [GnssLogger](https://github.com/google/gps-measurement-tools/blob/master/LOGGING_FORMAT.md)
  documents magnetic north and a screen-orientation convention for yaw.
  These matches certify availability, not heading accuracy, axis
  conventions in this release, independent gravity/bias separation, or
  equivalence to synthetic longitudinal acceleration. In particular,
  a device-produced orientation can depend on earlier inertial data:
  using it unchanged after B is masked could expose information from
  hidden cells. Joint timestamps do not rule that out.

The median within-cell mean raw acceleration **norm**, across the
individual runs, ranges from 9.790 to 9.917 m/s². It is not a
gravity-free signed channel. The median within-cell SD of that norm ranges
from 1.825 to 3.010 m/s² and is nonnegative by definition. It does not
stand in for signed acceleration either.

## What can be built on the exact same windows

On the [existing equal-magnitude panels](pmsd_dual_sign_real_scores.md),
build A as chord-projected position minus elapsed-fraction baseline
using only shared phone-fix endpoints. Build a **new** B representation
as the within-cell SD of the raw acceleration norm (instantaneous norm
is invariant under a rigid change of axes). Neither feature borrows
samples from another cell; compute B only from retained inertial rows,
and represent missing cells with the existing separate validity flag.
Use the same budgets on the raw streams, not on their feature summaries.

| Archived cohort | Windows | Shifted arms | Payloads verified including sync |
| --- | ---: | ---: | ---: |
| Vienna R16 | 28 | 198 | 226 |
| ULISS R17 | 12 | 60 | 72 |
| ULISS R18 | 23 | 114 | 137 |
| Total (not independent people) | 63 | 372 | 435 |

All 435 payloads are finite, have the same A and time columns within a
window, and are unchanged when modifying the hidden raw A/B entries.
The independent reference is used by the frozen window-admission path,
not for constructing these inputs. No neural inference, tuning, fitting
or real calibration was performed.

**Decision.** Do not apply R02 weights to the norm-SD representation or
report that as an external replication. The archived panels can supply a
held-out physical test for a **new**, feature-compatible frozen model.
Fit and calibrate that representation on independent source groups, keep
prediction-window selection and the archived scores separate from source
fitting, and use an A-only or mask-only control to tell sensor contents
from mask geometry. Alternatively, a signed-acceleration port would need
an independently verified, mask-safe attitude and bias handling path
before R02 can be tested under a defensible matching interpretation.
Neither path admits new strict metro trips, and 63 windows do not
establish an independent training/calibration/test split.

## Reproduction

Use the same hash-checked source paths as F06. No raw observations or
timestamps are emitted. Base commit:
`ab6e70f53e196f7d9da34d36177b9002b14d70ad`.

```sh
OPENBLAS_NUM_THREADS=1 python -m scripts.pmsd_real_input_contract \
  --uliss ../uliss --archive ../uliss.7z --readme ../uliss-readme.txt \
  --vienna ../vienna --out results/pmsd_real_input_contract.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -q
```

[Aggregate results](../results/pmsd_real_input_contract.json) ·
[Replay script](../scripts/pmsd_real_input_contract.py) ·
[Findings ledger](FINDINGS.md)
