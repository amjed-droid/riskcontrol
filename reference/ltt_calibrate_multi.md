# Learn then Test calibration for multiple simultaneous risks

Certifies candidate parameter values that control several risks at once.
For risk \`k\` with target level \`alpha\[k\]\`, the hypothesis
\\H\_{jk}: R_k(\lambda_j) \> \alpha_k\\ is tested with a
Hoeffding-Bentkus p-value, and all \`length(lambda) \* length(alpha)\`
hypotheses are tested jointly with a family-wise error rate (FWER)
controlling procedure at level \`delta\`. A value \`lambda\[j\]\` is
certified only when every one of its risk hypotheses is rejected, so
with probability at least \`1 - delta\` every certified value
simultaneously satisfies \\R_k(\lambda) \le \alpha_k\\ for all \`k\`
(Angelopoulos, Bates, Candes, Jordan and Lei, 2022, Section 3.3). A
typical use is controlling a false negative rate and a false discovery
rate together, where no single monotone loss exists.

## Usage

``` r
ltt_calibrate_multi(
  losses_list,
  lambda = NULL,
  alpha,
  delta = 0.1,
  B = 1,
  method = c("bonferroni", "holm", "fixed_sequence"),
  binary = FALSE
)
```

## Arguments

- losses_list:

  A list of loss matrices, one per risk, each with the same number of
  rows (calibration observations) and one column per value of
  \`lambda\`. Named lists give named risks in the output.

- lambda:

  Candidate parameter values ordered from most aggressive (least
  conservative) to safest (most conservative).

- alpha:

  Target risk levels, one per element of \`losses_list\` (a single value
  is recycled).

- delta:

  FWER level, a single number in \`(0, 1)\`.

- B:

  Upper bounds on the losses, one per risk (a single value is recycled).

- method:

  Multiple-testing procedure: \`"bonferroni"\`, \`"holm"\` or
  \`"fixed_sequence"\`.

- binary:

  Set to \`TRUE\` when every loss in every matrix is 0 or its bound
  \`B\`, for the tighter binary Hoeffding-Bentkus p-value.

## Value

An object of class \`riskcontrol_ltt_multi\`: a list with components
\`lambda_hat\` (first certified value, or \`NA\`), \`certified\`,
\`index\`, \`feasible\`, \`alpha\`, \`delta\`, \`B\`, \`n\`, \`method\`,
and \`table\`, a data frame with one row per grid value, the empirical
risk and p-value of every risk, and the certification status.

## Details

For \`method = "fixed_sequence"\`, hypotheses are tested starting from
the safest grid value and moving towards more aggressive values, testing
all risks at one value before moving to the next, and stopping at the
first non-rejection; the certified set is then a suffix of the grid.
Order \`lambda\` from most aggressive to safest, as in
\[ltt_calibrate()\].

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
# Risk 1: miscoverage. Risk 2: a stricter loss, 1{score > lambda - 0.1}.
losses1 <- outer(scores, lambda, function(s, l) as.numeric(s > l))
losses2 <- outer(scores, lambda, function(s, l) as.numeric(s > l - 0.1))
ltt_calibrate_multi(list(miscoverage = losses1, strict = losses2),
                    lambda, alpha = c(0.1, 0.2), delta = 0.1,
                    method = "holm", binary = TRUE)
#> Learn then Test, multiple risks (holm)
#>   risks             : miscoverage <= 0.1, strict <= 0.2 
#>   delta (FWER)      : 0.1 
#>   calibration n     : 500 
#>   certified lambda  : 0.95, 1.00 
#>   lambda_hat        : 0.95 (first certified)
```
