# Changelog

## riskcontrol 0.1.0.9000 (development version)

- Initial development version.
- The Waudby-Smith-Ramdas bound is now solved with Brent’s method
  instead of 60 bisection steps, about 3x faster on large grids with
  identical results.
- All calibration functions and
  [`diagnose_calibration()`](https://amjed-droid.github.io/riskcontrol/reference/diagnose_calibration.md)
  accept a `riskcontrol_losses` object directly, taking `lambda` and `B`
  from it;
  [`ltt_calibrate_multi()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate_multi.md)
  accepts a list of such objects.
- [`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
  gains `bound = "bernstein"`, the empirical Bernstein bound of Maurer
  and Pontil (2009).
- [`hb_pvalue()`](https://amjed-droid.github.io/riskcontrol/reference/hb_pvalue.md)
  and
  [`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
  gain `binary = TRUE` for the tighter Hoeffding-Bentkus p-value for 0/1
  losses.
- [`diagnose_calibration()`](https://amjed-droid.github.io/riskcontrol/reference/diagnose_calibration.md):
  pre-flight checks of a loss matrix (monotonicity, range, calibration
  size, per-method feasibility).
- [`ltt_calibrate_multi()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate_multi.md):
  Learn then Test for several simultaneous risks (e.g. FNR and FDR
  together) with joint FWER control.
- [`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md):
  conformal risk control over a lambda grid.
- [`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md):
  risk-controlling prediction sets with the Waudby-Smith-Ramdas hedged
  capital bound (default) or a Hoeffding upper confidence bound;
  abstains when no grid value certifies the bound.
- [`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md):
  Learn then Test with Hoeffding-Bentkus p-values
  ([`hb_pvalue()`](https://amjed-droid.github.io/riskcontrol/reference/hb_pvalue.md))
  and Bonferroni, Holm or fixed-sequence testing.
- [`empirical_risk()`](https://amjed-droid.github.io/riskcontrol/reference/empirical_risk.md):
  mean calibration loss per grid value.
- A vignette, “Distribution-free risk control with riskcontrol”,
  comparing the three guarantees on a multi-label example with an
  empirical check of each guarantee by simulation.
- Loss-matrix helpers
  [`loss_matrix_classification()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_classification.md),
  [`loss_matrix_multilabel()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_multilabel.md)
  (FNR/FDR),
  [`loss_matrix_binary()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_binary.md)
  (FNR/FPR) and
  [`loss_matrix_regression()`](https://amjed-droid.github.io/riskcontrol/reference/loss_matrix_regression.md)
  (interval miscoverage), returning matrices ready for the calibration
  functions.
