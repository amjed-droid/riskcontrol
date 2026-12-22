# Learn then Test calibration

Certifies candidate parameter values whose risk is controlled at level
`alpha`, by testing \\H_j: R(\lambda_j) \> \alpha\\ for each grid value
with a Hoeffding-Bentkus p-value and applying a family-wise error rate
(FWER) controlling procedure at level `delta`. With i.i.d. calibration
data and losses in \\\[0, B\]\\, every certified value simultaneously
satisfies \\R(\lambda) \le \alpha\\ with probability at least \\1 -
\delta\\ over the calibration sample, so any certified value may be
selected, even using the same data (Angelopoulos, Bates, Candes, Jordan
and Lei, 2022, Theorem 1). The loss need not be monotone in `lambda`.
For `method = "fixed_sequence"`, testing starts from the safest end of
the grid and moves towards more aggressive values, stopping at the first
value that cannot be certified.

## Usage

``` r
ltt_calibrate(
  losses,
  lambda = NULL,
  alpha,
  delta = 0.1,
  B = 1,
  method = c("bonferroni", "holm", "fixed_sequence"),
  binary = FALSE
)
```

## Arguments

- losses:

  Numeric matrix of calibration losses in \\\[0, B\]\\; rows are
  calibration observations and columns correspond to `lambda`. No
  monotonicity is required.

- lambda:

  Candidate parameter values ordered from most aggressive (least
  conservative) to safest (most conservative). The first certified value
  in this order is reported as `lambda_hat`.

- alpha:

  Target risk level, a single number in \\(0, B)\\.

- delta:

  FWER level, a single number in \\(0, 1)\\.

- B:

  Upper bound on the loss.

- method:

  Multiple-testing procedure: `"bonferroni"`, `"holm"` or
  `"fixed_sequence"`.

- binary:

  Set to `TRUE` when every loss is 0 or `B`, for the tighter binary
  Hoeffding-Bentkus p-value; see
  [`hb_pvalue()`](https://amjed-droid.github.io/riskcontrol/reference/hb_pvalue.md).

## Value

An object of class `riskcontrol_ltt`: a list with components
`lambda_hat` (first certified value in the supplied order, or `NA` if
none is certified), `certified` (all certified values), `index`,
`feasible`, `alpha`, `delta`, `B`, `n`, `method`, and `table`, a data
frame with the empirical risk, p-value and certification status at every
grid value.

## References

Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I. and Lei, L.
(2022). Learn then Test: Calibrating Predictive Algorithms to Achieve
Risk Control.
[doi:10.48550/arXiv.2110.01052](https://doi.org/10.48550/arXiv.2110.01052)

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
              method = "fixed_sequence")
#> Learn then Test (fixed_sequence)
#>   target risk alpha : 0.1 
#>   delta (FWER)      : 0.1 
#>   calibration n     : 500 
#>   certified lambda  : 0.95, 1.00 
#>   lambda_hat        : 0.95 (first certified)
```
