# Loss matrix for binary classification

Builds a loss matrix for the rule "predict positive when
`scores >= 1 - lambda`". With `loss = "fnr"` the loss is 1 for a missed
positive and 0 otherwise, so its expectation is the joint probability of
a positive case being missed; it is non-increasing in `lambda`. With
`loss = "fpr"` the loss is 1 for a false alarm; it is non-decreasing in
`lambda`, so use it with
[`ltt_calibrate`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
and the Bonferroni or Holm method. To control the false negative rate
among positives only, pass calibration observations with `y == 1` (and
likewise `y == 0` for the false positive rate).

## Usage

``` r
loss_matrix_binary(
  scores,
  y,
  lambda = seq(0, 1, by = 0.01),
  loss = c("fnr", "fpr")
)
```

## Arguments

- scores:

  Numeric vector of predicted probabilities of the positive class, in
  \\\[0, 1\]\\.

- y:

  Binary true labels, 0/1, one per observation.

- lambda:

  Strictly increasing grid in \\\[0, 1\]\\.

- loss:

  `"fnr"` (default) or `"fpr"`.

## Value

An object of class `riskcontrol_losses`.

## Examples

``` r
set.seed(1)
scores <- runif(200)
y <- rbinom(200, 1, scores)
lm <- loss_matrix_binary(scores[y == 1], y[y == 1])
crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 99 
#>   lambda_hat        : 0.66 
```
