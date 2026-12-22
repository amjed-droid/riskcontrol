# Group-conditional risk control

Calibrates separately within each group, so the risk guarantee holds
inside every group rather than only on average over the pooled
population. This is the risk-control analogue of Mondrian conformal
prediction: groups with harder prediction problems receive more
conservative parameter values than easier groups.

## Usage

``` r
calibrate_by_group(
  losses,
  lambda = NULL,
  group,
  alpha,
  delta = 0.1,
  B = 1,
  method = c("crc", "rcps", "ltt"),
  simultaneous = TRUE,
  ...
)
```

## Arguments

- losses:

  Numeric matrix of calibration losses, or a `riskcontrol_losses`
  object.

- lambda:

  Candidate parameter values ordered from most aggressive to safest;
  taken from `losses` when it is a `riskcontrol_losses` object.

- group:

  Group membership of each calibration observation: a vector of length
  `nrow(losses)` (factor, character or numeric).

- alpha:

  Target risk level, the same for every group, or a named vector with
  one level per group.

- delta:

  Guarantee-failure probability for RCPS and LTT.

- B:

  Upper bound on the loss.

- method:

  Calibration method: `"crc"`, `"rcps"` or `"ltt"`.

- simultaneous:

  Split `delta` over groups for a simultaneous guarantee (RCPS and LTT
  only).

- ...:

  Further arguments passed to the calibration function, such as `bound`
  for RCPS or `method`/`binary` for LTT. For LTT the multiple-testing
  method is passed as `ltt_method` to avoid clashing with `method` here.

## Value

An object of class `riskcontrol_groups`: a list with `results` (the
per-group calibration objects, named by group), `table` (one row per
group with its size, selected lambda and feasibility), `method`,
`alpha`, `delta` and `simultaneous`.

## Details

Each group is calibrated with
[`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md),
[`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
or
[`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
on its own calibration rows, so each group's guarantee is exactly that
method's guarantee conditional on group membership, provided calibration
and test observations are exchangeable (CRC) or i.i.d. (RCPS, LTT)
within each group. For the high-probability methods,
`simultaneous = TRUE` (the default) splits `delta` evenly over the
groups by Bonferroni, so all groups' guarantees hold simultaneously with
probability at least `1 - delta`; with `simultaneous = FALSE` each group
uses the full `delta` and the guarantees hold group by group. For CRC
the guarantee is in expectation within each group and needs no split.

Small groups may not certify any value under RCPS or LTT; this is
reported per group in the summary table rather than hidden.

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
group <- rep(c("easy", "hard"), each = 500)
scores <- c(runif(500, 0, 0.8), runif(500, 0.2, 1))
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
calibrate_by_group(losses, lambda, group, alpha = 0.1, method = "crc")
#> Group-conditional risk control (CRC)
#>  group   n alpha lambda_hat feasible
#>   easy 500   0.1       0.75     TRUE
#>   hard 500   0.1       0.95     TRUE
calibrate_by_group(losses, lambda, group, alpha = 0.1,
                   method = "rcps", delta = 0.1)
#> Group-conditional risk control (RCPS)
#>   delta             :0.1 (split over 2 groups: 0.05 each)
#>  group   n alpha lambda_hat feasible
#>   easy 500   0.1       0.75     TRUE
#>   hard 500   0.1       1.00     TRUE
```
