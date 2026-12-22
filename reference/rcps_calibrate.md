# Risk-controlling prediction sets calibration

Chooses the smallest (least conservative) value of `lambda` such that an
upper confidence bound on the risk stays below the target level `alpha`
at that value and at every more conservative grid value. With i.i.d.
calibration data and losses in \\\[0, B\]\\ that are non-increasing in
`lambda`, the selected value satisfies \\P(R(\hat\lambda) \le \alpha)
\ge 1 - \delta\\, where the probability is over the calibration sample
(Bates, Angelopoulos, Lei, Malik and Jordan, 2021). If no grid value
qualifies, the procedure abstains: `lambda_hat` is `NA` and `feasible`
is `FALSE`.

## Usage

``` r
rcps_calibrate(
  losses,
  lambda = NULL,
  alpha,
  delta = 0.1,
  B = 1,
  bound = c("wsr", "hoeffding", "bernstein")
)
```

## Arguments

- losses:

  Numeric matrix of calibration losses in \\\[0, B\]\\; rows are
  calibration observations, columns correspond to `lambda`, and each row
  must be non-increasing.

- lambda:

  Strictly increasing candidate parameter values, ordered from least to
  most conservative.

- alpha:

  Target risk level, a single number in \\(0, B)\\.

- delta:

  Guarantee-failure probability, a single number in \\(0, 1)\\.

- B:

  Upper bound on the loss.

- bound:

  Upper confidence bound to use: `"wsr"` (default), `"hoeffding"` or
  `"bernstein"`.

## Value

An object of class `riskcontrol_rcps`: a list with components
`lambda_hat` (selected value, or `NA` if none qualifies), `index`,
`feasible`, `alpha`, `delta`, `B`, `n`, `bound`, and `table`, a data
frame with the empirical risk and its upper confidence bound at every
grid value.

## Details

Two bounds are available. `"wsr"` (the default) is the
Waudby-Smith-Ramdas hedged capital bound, which adapts to the variance
of the loss and is the bound Bates et al. recommend for bounded losses;
it is much tighter than Hoeffding when the loss variance is small.
`"hoeffding"` is the simple bound \\\hat R^+(\lambda) = \hat
R_n(\lambda) + B\sqrt{\log(1/\delta)/(2n)}\\, included for comparison
and teaching.

## References

Bates, S., Angelopoulos, A. N., Lei, L., Malik, J. and Jordan, M. I.
(2021). Distribution-Free, Risk-Controlling Prediction Sets.
[doi:10.48550/arXiv.2101.02703](https://doi.org/10.48550/arXiv.2101.02703)

Waudby-Smith, I. and Ramdas, A. (2024). Estimating Means of Bounded
Random Variables by Betting. *Journal of the Royal Statistical Society:
Series B*, 86(1), 1–27.
[doi:10.1093/jrsssb/qkad009](https://doi.org/10.1093/jrsssb/qkad009)

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
#> Risk-controlling prediction sets (Waudby-Smith-Ramdas bound)
#>   target risk alpha : 0.1 
#>   delta             : 0.1 
#>   calibration n     : 500 
#>   lambda_hat        : 0.95 
rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
               bound = "hoeffding")
#> Risk-controlling prediction sets (Hoeffding bound)
#>   target risk alpha : 0.1 
#>   delta             : 0.1 
#>   calibration n     : 500 
#>   lambda_hat        : 0.95 
```
