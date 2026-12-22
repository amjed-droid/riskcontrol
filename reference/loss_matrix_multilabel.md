# Loss matrix for multi-label classification

Builds a loss matrix for prediction sets \\\\k : \mathrm{score}\_k \ge
1 - \lambda\\\\. With `loss = "fnr"` the loss is the per-observation
false negative rate \\1 - \mathrm{recall}\\ (0 when the observation has
no true labels), which is non-increasing in `lambda` and suits
[`crc_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md)
and
[`rcps_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md).
With `loss = "fdr"` the loss is the per-observation false discovery rate
\\1 - \mathrm{precision}\\ (0 when the set is empty); it is not monotone
in `lambda`, so use it with
[`ltt_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
and the Bonferroni or Holm method, not with fixed-sequence testing.

## Usage

``` r
loss_matrix_multilabel(
  scores,
  y,
  lambda = seq(0, 1, by = 0.01),
  loss = c("fnr", "fdr")
)
```

## Arguments

- scores:

  Numeric matrix of predicted label probabilities in \\\[0, 1\]\\; rows
  are calibration observations, columns are labels.

- y:

  Binary matrix of true labels, same dimensions as `scores`.

- lambda:

  Strictly increasing grid in \\\[0, 1\]\\.

- loss:

  `"fnr"` (default) or `"fdr"`.

## Value

An object of class `riskcontrol_losses`.

## Examples

``` r
set.seed(1)
scores <- matrix(runif(400), nrow = 100, ncol = 4)
y <- matrix(rbinom(400, 1, 0.3), nrow = 100, ncol = 4)
lm <- loss_matrix_multilabel(scores, y)
rcps_calibrate(lm$losses, lm$lambda, alpha = 0.1, delta = 0.1)
#> Risk-controlling prediction sets (Waudby-Smith-Ramdas bound)
#>   target risk alpha : 0.1 
#>   delta             : 0.1 
#>   calibration n     : 100 
#>   lambda_hat        : 0.93 
```
