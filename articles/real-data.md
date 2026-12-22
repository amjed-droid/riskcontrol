# Risk control on real data

This vignette runs the package end to end on real data sets shipped with
R and MASS: false-negative-rate control for diabetes screening,
prediction intervals for Boston housing prices, and spatially localized
intervals for Fiji earthquakes, where the spatial bridge to the
`spconform` package comes in. All splits are seeded, so the numbers
below reproduce exactly.

``` r
library(riskcontrol)
library(MASS)
set.seed(42)
```

## False negative rate: Pima diabetes

A logistic model screens for diabetes. The risk we control is the false
negative rate among people who actually have diabetes, at
$`\alpha = 0.1`$, calibrating only on positive calibration cases.

``` r
d <- rbind(Pima.tr, Pima.te)
idx <- sample(nrow(d))
tr <- d[idx[1:266], ]; ca <- d[idx[267:399], ]; te <- d[idx[400:532], ]
fit <- glm(type ~ ., data = tr, family = binomial)
ca_pos <- ca[ca$type == "Yes", ]; te_pos <- te[te$type == "Yes", ]
s_ca <- predict(fit, ca_pos, type = "response")
s_te <- predict(fit, te_pos, type = "response")
lm <- loss_matrix_binary(s_ca, rep(1, nrow(ca_pos)),
                         lambda = seq(0, 1, by = 0.02), loss = "fnr")
diagnose_calibration(lm, alpha = 0.1)
#> Calibration diagnosis
#>   [ok     ] dimensions: 47 calibration observations, 51 candidate lambda values
#>   [ok     ] finite losses: all losses are finite
#>   [ok     ] lambda order: strictly increasing, least to most conservative
#>   [ok     ] loss range: all losses in [0, 1]; observed range [0, 1]
#>   [ok     ] binary losses: losses are 0/B, so binary = TRUE is available in LTT
#>   [ok     ] monotonicity: every row is non-increasing in lambda (CRC and RCPS apply)
#>   [ok     ] empirical risk: risk ranges from 1 (most aggressive) to 0 (safest)
#>   [warning] calibration size: n = 47; Hoeffding-width floor for alpha = 0.1, delta = 0.1 is about n = 116
#>   [ok     ] CRC feasibility: some grid value satisfies the adjusted-risk inequality
#>   [ok     ] RCPS feasibility (WSR): some grid value certifies the WSR bound
#>   [warning] LTT feasibility (Holm): 0 of 51 values would be certified
```

The diagnosis warns that 47 positive calibration cases are few, and that
Holm’s LTT would certify nothing here. CRC and RCPS still apply:

``` r
crc <- crc_calibrate(lm, alpha = 0.1)
rcps <- rcps_calibrate(lm, alpha = 0.1, delta = 0.1)
c(CRC = mean(!binary_decisions(s_te, crc)),
  RCPS = mean(!binary_decisions(s_te, rcps)))
#>        CRC       RCPS 
#> 0.08510638 0.04255319
```

Both test false negative rates are below the 0.1 target, RCPS more
conservatively, matching its stronger guarantee.

## Prediction intervals: Boston housing

``` r
idx <- sample(nrow(Boston))
tr <- Boston[idx[1:253], ]; ca <- Boston[idx[254:380], ]
te <- Boston[idx[381:506], ]
fit <- lm(medv ~ ., data = tr)
lm2 <- loss_matrix_regression(ca$medv, lambda = seq(0, 20, by = 0.5),
                              pred = predict(fit, ca))
rcps <- rcps_calibrate(lm2, alpha = 0.1, delta = 0.1)
iv <- prediction_intervals(pred = predict(fit, te), lambda = rcps)
c(lambda = rcps$lambda_hat,
  miscoverage = mean(te$medv < iv$lower | te$medv > iv$upper),
  mean_width = mean(iv$upper - iv$lower))
#>      lambda miscoverage  mean_width 
#>  9.00000000  0.03174603 18.00000000
```

The high-probability guarantee is bought with width: test miscoverage is
well under 0.1 at this calibration size.

## Spatially localized control: Fiji earthquakes

Earthquake magnitudes near Fiji, predicted from depth and station count.
Calibration is localized around a target location with the Gaussian
kernel weights of the `spconform` package, so risk control is local
rather than averaged over the whole region.

``` r
q <- quakes[sample(nrow(quakes)), ]
tr <- q[1:500, ]; ca <- q[501:800, ]; te <- q[801:1000, ]
fit <- lm(mag ~ depth + stations, data = tr)
lm3 <- loss_matrix_regression(ca$mag, lambda = seq(0, 1.5, by = 0.05),
                              pred = predict(fit, ca))
target <- c(median(te$lat), median(te$long))
w <- spatial_weights(cbind(ca$lat, ca$long), target, bandwidth = 2)
global <- crc_calibrate(lm3, alpha = 0.1)
local <- crc_calibrate_weighted(lm3, weights = w, alpha = 0.1)
near <- sqrt((te$lat - target[1])^2 + (te$long - target[2])^2) < 2
misc <- function(l) mean(abs(te$mag[near] - predict(fit, te[near, ])) > l)
c(global_lambda = global$lambda_hat, global_local_risk = misc(global$lambda_hat),
  weighted_lambda = local$lambda_hat, weighted_local_risk = misc(local$lambda_hat),
  ess = local$ess)
#>       global_lambda   global_local_risk     weighted_lambda weighted_local_risk 
#>          0.35000000          0.03921569          0.35000000          0.03921569 
#>                 ess 
#>        114.02536068
```

Here the two agree: the target region is fairly homogeneous with the
rest, so localization has nothing to correct. In simulations with a
genuinely harder sub-region, the global procedure’s local risk reached
0.32 at $`\alpha = 0.1`$ while the weighted one brought it to 0.07; see
`simulations/spconform-merge-test.R` in the source repository. Weighted
CRC with kernel weights is practical local calibration, not an exact
guarantee under spatial dependence; the help page for
[`crc_calibrate_weighted()`](https://amjed-droid.github.io/riskcontrol/reference/spatial_risk_control.md)
states the limits.
