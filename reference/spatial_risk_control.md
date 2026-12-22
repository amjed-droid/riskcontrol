# Spatially localized risk control

Bridges this package with the spatial conformal prediction framework of
the `spconform` package (Mao, Martin and Reich, 2021): calibration
observations receive Gaussian kernel weights `exp(-d^2 / (2 h^2))` by
their distance `d` to a target location, exactly as in `spconform`, and
conformal risk control is then run with those weights so that control is
local to the target rather than averaged over the whole calibration
region.

## Usage

``` r
spatial_weights(coords, target, bandwidth)

effective_sample_size(weights, floor = 1)

crc_calibrate_weighted(
  losses,
  lambda = NULL,
  weights,
  alpha,
  B = 1,
  test_weight = 1
)
```

## Arguments

- coords:

  Numeric matrix of calibration coordinates (rows are observations).

- target:

  Numeric vector giving the target location, of length `ncol(coords)`.

- bandwidth:

  Positive kernel bandwidth `h`, on the coordinate scale;
  `spconform::select_bandwidth()` can choose it.

- weights:

  Non-negative calibration weights, one per row of `losses`, with at
  least one positive value.

- floor:

  Minimum value for the effective sample size.

- losses:

  Numeric matrix of calibration losses, or a `riskcontrol_losses`
  object.

- lambda:

  Candidate parameter values ordered from most aggressive to safest;
  taken from `losses` when it is a `riskcontrol_losses` object.

- alpha:

  Target risk level in `(0, B)`.

- B:

  Upper bound on the loss.

- test_weight:

  Weight of the test point, \\w\_{n+1}\\. The default 1 matches a kernel
  weight at distance zero.

## Value

`spatial_weights()` returns a numeric vector of weights in `(0, 1]`.
`effective_sample_size()` returns a single number.
`crc_calibrate_weighted()` returns an object of class `riskcontrol_crc`
with extra fields `weights`, `test_weight` and `ess`.

## Details

`crc_calibrate_weighted()` implements the weighted form of conformal
risk control (the covariate-shift extension of Angelopoulos et al.,
2024): it chooses the smallest `lambda` with \$\$\frac{\sum_i w_i
L_i(\lambda) + w\_{n+1} B} {\sum_i w_i + w\_{n+1}} \le \alpha.\$\$ The
exact expectation guarantee of weighted CRC holds under weighted
exchangeability, that is when the weights are the true likelihood ratio
between the test and calibration distributions. Spatial kernel weights
are not a likelihood ratio, so with them this is practical local
calibration under spatial dependence, not an exact guarantee; it should
be read the same way as the local calibration in `spconform`.
`effective_sample_size()` reports how concentrated the weights are,
\\(\sum w_i)^2 / \sum w_i^2\\, optionally floored, which is the quantity
that governs how much local information the calibration really contains.

## References

Mao, H., Martin, R. and Reich, B. J. (2021). Valid model-free spatial
prediction. Journal of the American Statistical Association. The
`spconform` package implements this framework.

Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster, T.
(2024). Conformal Risk Control. arXiv:2208.02814.

## Examples

``` r
set.seed(1)
coords <- cbind(runif(500), runif(500))
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
w <- spatial_weights(coords, target = c(0.5, 0.5), bandwidth = 0.3)
effective_sample_size(w)
#> [1] 393.8481
crc_calibrate_weighted(losses, lambda, weights = w, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 500 
#>   lambda_hat        : 0.95 
```
