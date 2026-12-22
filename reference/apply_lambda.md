# Apply a calibrated lambda to new data

Turns a calibrated parameter value into predictions on new data, using
exactly the rules the loss-matrix helpers calibrate: prediction sets
\\\\k : \text{score}\_k \ge 1 - \lambda\\\\ for classification and
multi-label tasks, positive decisions when `score >= 1 - lambda` for
binary tasks, and intervals `pred +/- lambda` or
`[lower - lambda, upper + lambda]` for regression. `lambda` may be a
number or a calibration result, in which case its `lambda_hat` is used;
applying a result that abstained (`lambda_hat = NA`) is an error, since
no value was certified.

## Usage

``` r
prediction_sets(scores, lambda)

binary_decisions(scores, lambda)

prediction_intervals(pred = NULL, lambda, lower = NULL, upper = NULL)
```

## Arguments

- scores:

  Numeric matrix of predicted probabilities in `[0, 1]` for
  `prediction_sets()` (rows are observations, columns are classes or
  labels; column names become set labels), or a numeric vector of
  positive-class scores for `binary_decisions()`.

- lambda:

  A single number, or a calibration result with a non-missing
  `lambda_hat`.

- pred:

  Point predictions for `prediction_intervals()`.

- lower, upper:

  Base interval bounds to expand by `lambda`.

## Value

`prediction_sets()` returns a list of label vectors, one per
observation. `binary_decisions()` returns a logical vector.
`prediction_intervals()` returns a data frame with `lower` and `upper`
columns.

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
fit <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
binary_decisions(c(0.2, 0.9), fit)
#> [1] TRUE TRUE
prediction_intervals(pred = c(10, 20), lambda = 2.5)
#>   lower upper
#> 1   7.5  12.5
#> 2  17.5  22.5
class_scores <- matrix(runif(3 * 4), 3, 4,
                       dimnames = list(NULL, letters[1:4]))
prediction_sets(class_scores, lambda = 0.8)
#> [[1]]
#> [1] "a" "b" "c" "d"
#> 
#> [[2]]
#> [1] "a" "b" "c" "d"
#> 
#> [[3]]
#> [1] "a" "b" "c" "d"
#> 
```
