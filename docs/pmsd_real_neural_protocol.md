# F09 protocol: first feature-compatible real-record neural pilot

Follows [F08](pmsd_real_input_contract.md). The question is whether the
interval placement/half-width pattern observed in F06 and F07 also occurs
for a frozen, newly fitted neural predictor on the existing **physical,
non-transfer** recordings, and whether using retained inertial values
changes the paired contrast relative to seeing the mask only. This
protocol is fixed before generating learned predictions. Earlier Gaussian
results are already public; this is not a previously untouched corpus.

## Fixed records and roles

Reuse the exact 63 mirrored-support windows and coordinates in R16–R18.
Fit only Vienna R16 (three instrumentation sessions, 28 windows). Use
only ULISS S1 (R18 TEST_02 and TEST_03, nine windows) for the fixed
equal-trip-side adjustment. Score only ULISS S2 (R17 TEST_06 and R18
TEST_04/05, 26 windows); report static-run and moving-run scores as well
as an equal-window combined S2 summary, never as independent people.
Fit/calibration/test sources do not share persons or traversals by source
provenance; there is one calibration person and one test person, and the
instrumented source does not establish a walking population. Do not
reverse these roles or change periods after seeing results.

## Model and controls

Use the F08 data definition byte-for-byte in meaning: phone-only
projected chord residual in A and within-cell acceleration-norm SD in B.
No orientation or independent reference enters the features. Use 22
cells with four flattened channels in row-major order:
A residual / 5 m, B activity / (3 m/s²), A present, B present. The
relative-time column is constant across windows and omitted because
cell position is encoded by flattening. Target is independent
midpoint projection minus half the phone chord, divided by 5 m for
training. Apply the original masks to raw measurements and preserve
zero versus missing. Record three variants on identical rows:

1. full features;
2. identical A and B validity, but all B values replaced by zero (mask-only);
3. identical A with B values **and** B validity zeroed (A-only invariant).

Each variant uses an 8-unit tanh hidden layer plus three linear quantile
heads (0.05/0.50/0.95). Initialize both weight matrices with PCG64 seed
1729 and Gaussian SD 1/sqrt(fan-in), zero biases. Fit 600 full-batch Adam
updates, learning rate 0.01, betas (0.9, 0.999), epsilon 1e-8, and
0.001 L2 coefficient using penalty 0.5 × coefficient × sum of squared
weights, no bias penalty. Average pinball loss across heads. Give Vienna
sessions equal weight, then windows equal weight, then sync half total
weight and each shifted sign one quarter, shared equally among that
sign's offsets. Sort the three predictions before evaluation; rescale
and use the independent S1 outcomes only for one shared additive
nonnegative interval adjustment per variant via the existing
`decision_kernel.calibration` trip-side routine. Save learned parameters
before S1, and the pads before S2 prediction. No hyperparameter search,
model selection, sensor normalization from ULISS or test feedback.

## Reporting

For each control, report raw and adjusted synchronous/shifted coverage,
width, MAE, proper 90% interval score, three joint contrast signs with
the width/error cross-product, and center/half-width attribution for the
adjusted full model. Report both earlier/later outcomes, with S2 split
by previously fixed static/moving subsets. Check that the A-only arm is
invariant. The paired full-minus-mask-only contrast tests added use of
inertial values by these particular separately fitted models; no
claim of isolation from all training effects. Only nominal reference
labels in this first pilot (no alternate-label selection). S9 inference,
nominal coverage guarantees and actual transfer claims are out of scope.
A null, unfavorable or unstable result must be reported as run.
