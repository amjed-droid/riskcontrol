# Hoeffding-Bentkus p-value for a risk hypothesis

Computes a finite-sample valid p-value for the null hypothesis \\H:
R(\lambda) \> \alpha\\, where \\R(\lambda)\\ is the expected loss, from
the empirical risk on `n` i.i.d. calibration observations with losses in
\\\[0, 1\]\\ (Angelopoulos, Bates, Candes, Jordan and Lei, 2022,
Proposition 1). Small p-values are evidence that the risk is controlled
at level `alpha`.

## Usage

``` r
hb_pvalue(risk_hat, n, alpha, binary = FALSE)
```

## Arguments

- risk_hat:

  Empirical risk(s), each in \\\[0, 1\]\\.

- n:

  Calibration sample size (a single positive integer).

- alpha:

  Target risk level, a single number in \\(0, 1)\\.

- binary:

  Set to `TRUE` when the loss is binary (0/1): the Bentkus term then
  needs no factor `e` and the p-value is tighter (Angelopoulos et al.,
  2022, Section 3.2). Using it for non-binary losses invalidates the
  p-value.

## Value

A numeric vector of p-values in \\\[0, 1\]\\, the same length as
`risk_hat`.

## References

Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I. and Lei, L.
(2022). Learn then Test: Calibrating Predictive Algorithms to Achieve
Risk Control.
[doi:10.48550/arXiv.2110.01052](https://doi.org/10.48550/arXiv.2110.01052)

## Examples

``` r
hb_pvalue(risk_hat = c(0.02, 0.05, 0.09, 0.12), n = 500, alpha = 0.1)
#> [1] 3.087130e-12 9.623025e-05 6.923172e-01 1.000000e+00
```
