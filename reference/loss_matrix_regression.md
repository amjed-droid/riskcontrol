# Loss matrix for regression intervals

Builds the miscoverage loss matrix for prediction intervals. Supply
either point predictions `pred`, giving intervals \\\[\mathrm{pred} -
\lambda, \mathrm{pred} + \lambda\]\\, or base intervals `lower`/`upper`
(for example from quantile regression), expanded to \\\[\mathrm{lower} -
\lambda, \mathrm{upper} + \lambda\]\\. The loss is 1 when `y` falls
outside the interval and is non-increasing in `lambda`, so controlling
it at level `alpha` controls the interval miscoverage rate.

## Usage

``` r
loss_matrix_regression(y, lambda, pred = NULL, lower = NULL, upper = NULL)
```

## Arguments

- y:

  Numeric vector of true values.

- lambda:

  Strictly increasing, non-negative grid of half-widths (with `pred`) or
  expansion amounts (with `lower`/`upper`), on the scale of `y`.

- pred:

  Numeric vector of point predictions, or `NULL`.

- lower, upper:

  Numeric vectors of base interval endpoints, or `NULL`.

## Value

An object of class `riskcontrol_losses`.

## Examples

``` r
set.seed(1)
y <- rnorm(200)
pred <- y + rnorm(200, sd = 0.5)
lm <- loss_matrix_regression(y, lambda = seq(0, 2, by = 0.05),
                             pred = pred)
crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 200 
#>   lambda_hat        : 0.9 
```
