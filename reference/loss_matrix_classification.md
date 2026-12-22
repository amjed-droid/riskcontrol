# Loss matrix for multi-class classification

Builds the miscoverage loss matrix for prediction sets \\\\k :
\mathrm{score}\_k \ge 1 - \lambda\\\\: larger `lambda` gives larger sets
and smaller loss, so the loss is non-increasing in `lambda` and can be
used with
[`crc_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md)
and
[`rcps_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
as well as
[`ltt_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md).
Controlling this loss at level `alpha` is controlling the miscoverage
rate of the sets.

## Usage

``` r
loss_matrix_classification(scores, y, lambda = seq(0, 1, by = 0.01))
```

## Arguments

- scores:

  Numeric matrix of predicted class probabilities in \\\[0, 1\]\\; rows
  are calibration observations, columns are classes. Column names, if
  present, are used to match character or factor `y`.

- y:

  True class of each observation: integer indices in `1:ncol(scores)`,
  or labels matching `colnames(scores)`.

- lambda:

  Strictly increasing grid in \\\[0, 1\]\\.

## Value

An object of class `riskcontrol_losses` with components `losses` (0/1
miscoverage matrix), `lambda`, `task`, `loss`, `B` and `monotone`.

## Examples

``` r
set.seed(1)
scores <- matrix(runif(300), nrow = 100, ncol = 3)
scores <- scores / rowSums(scores)
y <- sample(1:3, 100, replace = TRUE)
lm <- loss_matrix_classification(scores, y)
crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 100 
#>   lambda_hat        : 0.93 
```
