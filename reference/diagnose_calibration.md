# Diagnose a calibration loss matrix before calibrating

Checks a calibration loss matrix against the assumptions and practical
requirements of the calibration functions, and reports what would happen
at a given target level before any guarantee is claimed. This is a
diagnostic, not a calibration: it never selects a value of `lambda` for
use, it only tells you whether the input is well formed, whether the
monotonicity and boundedness assumptions hold, whether the calibration
sample is large enough for high-probability certification at `alpha` and
`delta`, and whether each method would find a feasible value.

## Usage

``` r
diagnose_calibration(losses, lambda = NULL, alpha = NULL, delta = 0.1, B = 1)
```

## Arguments

- losses:

  Numeric matrix of calibration losses; rows are calibration
  observations, columns correspond to `lambda`.

- lambda:

  Candidate parameter values, ordered from most aggressive (least
  conservative) to safest (most conservative).

- alpha:

  Optional target risk level. When supplied, feasibility of
  [`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md),
  [`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
  and
  [`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
  at this level is reported.

- delta:

  Guarantee-failure probability used for the high-probability
  feasibility checks.

- B:

  Upper bound on the loss.

## Value

An object of class `riskcontrol_diagnosis`: a list with `checks`, a data
frame with one row per check (`check`, `status` one of `"ok"`,
`"warning"` or `"problem"`, and `detail`), plus `n`, `grid_size`,
`empirical_risk` and `monotone`.

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
diagnose_calibration(losses, lambda, alpha = 0.1)
#> Calibration diagnosis
#>   [ok     ] dimensions: 500 calibration observations, 11 candidate lambda values
#>   [ok     ] finite losses: all losses are finite
#>   [ok     ] lambda order: strictly increasing, least to most conservative
#>   [ok     ] loss range: all losses in [0, 1]; observed range [0, 1]
#>   [ok     ] binary losses: losses are 0/B, so binary = TRUE is available in LTT
#>   [ok     ] monotonicity: every row is non-increasing in lambda (CRC and RCPS apply)
#>   [ok     ] empirical risk: risk ranges from 0.46 (most aggressive) to 0 (safest)
#>   [ok     ] calibration size: n = 500; Hoeffding-width floor for alpha = 0.1, delta = 0.1 is about n = 116
#>   [ok     ] CRC feasibility: some grid value satisfies the adjusted-risk inequality
#>   [ok     ] RCPS feasibility (WSR): some grid value certifies the WSR bound
#>   [ok     ] LTT feasibility (Holm): 2 of 11 values would be certified
```
