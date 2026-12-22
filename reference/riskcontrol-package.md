# riskcontrol: Distribution-Free Risk Control for Predictive Algorithms

Calibrates a one-parameter family of predictive algorithms on held-out
data so that a user-chosen expected loss is controlled at a target
level. Three complementary guarantees are provided:
[`crc_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md)
controls the expected test loss under exchangeability (conformal risk
control);
[`rcps_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
controls the risk with high probability over the calibration sample
(risk-controlling prediction sets); and
[`ltt_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
certifies a set of parameter values simultaneously without requiring the
loss to be monotone in the parameter (Learn then Test).

## Details

All functions take a matrix of calibration losses whose rows are
calibration observations and whose columns correspond to candidate
parameter values.
