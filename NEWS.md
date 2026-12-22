# riskcontrol 0.1.0.9000 (development version)

* Initial development version.
* Spatial bridge to `spconform`: `spatial_weights()` (Gaussian
  kernel weights as in spconform), `effective_sample_size()` and
  `crc_calibrate_weighted()` for spatially localized risk control,
  documented as practical local calibration rather than an exact
  guarantee under spatial dependence.
* `prediction_sets()`, `binary_decisions()` and
  `prediction_intervals()` apply a calibrated lambda (or a whole
  calibration result) to new data.
* `calibrate_by_group()`: group-conditional (Mondrian) risk control,
  calibrating separately within each group with an optional
  Bonferroni split of delta for a simultaneous guarantee.
* `plot()` methods for all calibration results, showing the empirical
  risk, the compared bound or certified values, and the target level.
* The Waudby-Smith-Ramdas bound is now solved with Brent's method
  instead of 60 bisection steps, about 3x faster on large grids with
  identical results.
* All calibration functions and `diagnose_calibration()` accept a
  `riskcontrol_losses` object directly, taking `lambda` and `B` from
  it; `ltt_calibrate_multi()` accepts a list of such objects.
* `rcps_calibrate()` gains `bound = "bernstein"`, the empirical
  Bernstein bound of Maurer and Pontil (2009).
* `hb_pvalue()` and `ltt_calibrate()` gain `binary = TRUE` for the
  tighter Hoeffding-Bentkus p-value for 0/1 losses.
* `diagnose_calibration()`: pre-flight checks of a loss matrix
  (monotonicity, range, calibration size, per-method feasibility).
* `ltt_calibrate_multi()`: Learn then Test for several simultaneous
  risks (e.g. FNR and FDR together) with joint FWER control.
* `crc_calibrate()`: conformal risk control over a lambda grid.
* `rcps_calibrate()`: risk-controlling prediction sets with the
  Waudby-Smith-Ramdas hedged capital bound (default) or a Hoeffding
  upper confidence bound; abstains when no grid value certifies the bound.
* `ltt_calibrate()`: Learn then Test with Hoeffding-Bentkus p-values
  (`hb_pvalue()`) and Bonferroni, Holm or fixed-sequence testing.
* `empirical_risk()`: mean calibration loss per grid value.
* A vignette, "Distribution-free risk control with riskcontrol",
  comparing the three guarantees on a multi-label example with an
  empirical check of each guarantee by simulation.
* Loss-matrix helpers `loss_matrix_classification()`,
  `loss_matrix_multilabel()` (FNR/FDR), `loss_matrix_binary()`
  (FNR/FPR) and `loss_matrix_regression()` (interval miscoverage),
  returning matrices ready for the calibration functions.
