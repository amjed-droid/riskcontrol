# Conformal risk control calibration

Chooses the smallest (least conservative) value of `lambda` whose
adjusted empirical risk does not exceed the target level `alpha`:
\$\$\hat\lambda = \inf\\\lambda : \frac{n}{n+1}\hat R_n(\lambda) +
\frac{B}{n+1} \le \alpha\\.\$\$ Under exchangeability of the calibration
and test observations, losses that are non-increasing in `lambda` and
bounded above by `B`, and a loss at the most conservative grid value
that does not exceed `alpha`, the selected value controls the expected
test loss: \\E\[L\_{n+1}(\hat\lambda)\] \le \alpha\\ (Angelopoulos,
Bates, Fisch, Lei and Schuster, 2024, Theorem 1). If no grid value
satisfies the inequality, the most conservative value is returned with
`feasible = FALSE`, following the convention of the original paper.

## Usage

``` r
crc_calibrate(losses, lambda = NULL, alpha, B = 1)
```

## Arguments

- losses:

  Numeric matrix of calibration losses in \\\[0, B\]\\; rows are
  calibration observations, columns correspond to `lambda`, and each row
  must be non-increasing.

- lambda:

  Strictly increasing candidate parameter values, ordered from least to
  most conservative. Include the most conservative value available, at
  which the loss should not exceed `alpha`.

- alpha:

  Target risk level, a single number in \\(0, B)\\.

- B:

  Upper bound on the loss.

## Value

An object of class `riskcontrol_crc`: a list with components
`lambda_hat` (selected value), `index` (its position in `lambda`),
`feasible` (whether some grid value satisfied the adjusted-risk
inequality), `alpha`, `B`, `n`, and `table`, a data frame with the
empirical and adjusted risk at every grid value.

## References

Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster, T.
(2024). Conformal Risk Control. In *Proceedings of the 12th
International Conference on Learning Representations*.
[doi:10.48550/arXiv.2208.02814](https://doi.org/10.48550/arXiv.2208.02814)

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
crc_calibrate(losses, lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 500 
#>   lambda_hat        : 0.95 
```
