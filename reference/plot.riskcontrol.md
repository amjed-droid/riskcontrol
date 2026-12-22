# Plot a calibration result

Plots the empirical risk over the lambda grid together with the quantity
each method compares against the target level `alpha`: the adjusted risk
for conformal risk control, the upper confidence bound for
risk-controlling prediction sets, and the certified values for Learn
then Test. For multiple risks, each risk is plotted relative to its own
target level, so values below the horizontal line at 1 meet their
target.

## Usage

``` r
# S3 method for class 'riskcontrol_crc'
plot(x, ...)

# S3 method for class 'riskcontrol_rcps'
plot(x, ...)

# S3 method for class 'riskcontrol_ltt'
plot(x, ...)

# S3 method for class 'riskcontrol_ltt_multi'
plot(x, ...)

# S3 method for class 'riskcontrol_groups'
plot(x, ...)
```

## Arguments

- x:

  A calibration result from
  [`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md),
  [`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md),
  [`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md)
  or
  [`ltt_calibrate_multi()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate_multi.md).

- ...:

  Further graphical parameters passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

The result `x`, invisibly.

## Examples

``` r
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
plot(crc_calibrate(losses, lambda, alpha = 0.1))

plot(rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1))

plot(ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
                   method = "holm"))
```
