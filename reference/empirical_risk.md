# Empirical risk over a lambda grid

Computes the mean calibration loss for each candidate value of the
tuning parameter.

## Usage

``` r
empirical_risk(losses)
```

## Arguments

- losses:

  Numeric matrix of calibration losses; rows are calibration
  observations and columns correspond to candidate parameter values.

## Value

A numeric vector with one empirical risk per column of `losses`.

## Examples

``` r
losses <- matrix(c(1, 0, 0,
                   1, 1, 0,
                   0, 0, 0,
                   1, 0, 0), nrow = 4, byrow = TRUE)
empirical_risk(losses)
#> [1] 0.75 0.25 0.00
```
