# Package index

## Calibration

The three calibration frameworks and the multi-risk extension.

- [`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md)
  : Conformal risk control calibration
- [`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
  : Risk-controlling prediction sets calibration
- [`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
  : Learn then Test calibration
- [`ltt_calibrate_multi()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate_multi.md)
  : Learn then Test calibration for multiple simultaneous risks
- [`hb_pvalue()`](https://amjed-droid.github.io/riskcontrol/reference/hb_pvalue.md)
  : Hoeffding-Bentkus p-value for a risk hypothesis
- [`calibrate_by_group()`](https://amjed-droid.github.io/riskcontrol/reference/calibrate_by_group.md)
  : Group-conditional risk control
- [`spatial_weights()`](https://amjed-droid.github.io/riskcontrol/reference/spatial_risk_control.md)
  [`effective_sample_size()`](https://amjed-droid.github.io/riskcontrol/reference/spatial_risk_control.md)
  [`crc_calibrate_weighted()`](https://amjed-droid.github.io/riskcontrol/reference/spatial_risk_control.md)
  : Spatially localized risk control

## Applying results

- [`prediction_sets()`](https://amjed-droid.github.io/riskcontrol/reference/apply_lambda.md)
  [`binary_decisions()`](https://amjed-droid.github.io/riskcontrol/reference/apply_lambda.md)
  [`prediction_intervals()`](https://amjed-droid.github.io/riskcontrol/reference/apply_lambda.md)
  : Apply a calibrated lambda to new data

## Diagnostics

- [`diagnose_calibration()`](https://amjed-droid.github.io/riskcontrol/reference/diagnose_calibration.md)
  : Diagnose a calibration loss matrix before calibrating
- [`empirical_risk()`](https://amjed-droid.github.io/riskcontrol/reference/empirical_risk.md)
  : Empirical risk over a lambda grid

## Package and plotting

- [`riskcontrol`](https://amjed-droid.github.io/riskcontrol/reference/riskcontrol-package.md)
  [`riskcontrol-package`](https://amjed-droid.github.io/riskcontrol/reference/riskcontrol-package.md)
  : riskcontrol: Distribution-Free Risk Control for Predictive
  Algorithms
- [`plot(`*`<riskcontrol_crc>`*`)`](https://amjed-droid.github.io/riskcontrol/reference/plot.riskcontrol.md)
  [`plot(`*`<riskcontrol_rcps>`*`)`](https://amjed-droid.github.io/riskcontrol/reference/plot.riskcontrol.md)
  [`plot(`*`<riskcontrol_ltt>`*`)`](https://amjed-droid.github.io/riskcontrol/reference/plot.riskcontrol.md)
  [`plot(`*`<riskcontrol_ltt_multi>`*`)`](https://amjed-droid.github.io/riskcontrol/reference/plot.riskcontrol.md)
  [`plot(`*`<riskcontrol_groups>`*`)`](https://amjed-droid.github.io/riskcontrol/reference/plot.riskcontrol.md)
  : Plot a calibration result

## Loss matrices

Build calibration loss matrices from model scores.

- [`loss_matrix_classification()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_classification.md)
  : Loss matrix for multi-class classification
- [`loss_matrix_multilabel()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_multilabel.md)
  : Loss matrix for multi-label classification
- [`loss_matrix_binary()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_binary.md)
  : Loss matrix for binary classification
- [`loss_matrix_regression()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_regression.md)
  : Loss matrix for regression intervals
