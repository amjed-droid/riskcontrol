# riskcontrol

[![R-CMD-check](https://github.com/amjed-droid/riskcontrol/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/amjed-droid/riskcontrol/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://amjed-droid.github.io/riskcontrol/)
[![License:
MIT](https://img.shields.io/badge/license-MIT-green.svg)](https://amjed-droid.github.io/riskcontrol/LICENSE)

Distribution-free risk control for predictive algorithms in R.

`riskcontrol` calibrates a one-parameter family of predictive algorithms
on held-out data so that a user-chosen expected loss is controlled at a
target level. It implements three complementary frameworks from the
literature:

| Function | Framework | Guarantee |
|----|----|----|
| [`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md) | Conformal Risk Control (Angelopoulos et al., 2024) | Expected test loss at most `alpha`, under exchangeability |
| [`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md) | Risk-Controlling Prediction Sets (Bates et al., 2021) | Risk at most `alpha` with probability at least `1 - delta` over the calibration sample |
| [`ltt_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate.md) | Learn then Test (Angelopoulos et al., 2022) | Every certified parameter value has risk at most `alpha`, simultaneously, with probability at least `1 - delta`; the loss need not be monotone |
| [`crc_calibrate_weighted()`](https://amjed-droid.github.io/riskcontrol/reference/spatial_risk_control.md) + [`spatial_weights()`](https://amjed-droid.github.io/riskcontrol/reference/spatial_risk_control.md) | Spatially localized risk control, bridging to the `spconform` package | Practical local calibration under spatial dependence (not an exact guarantee; see the help page) |
| [`calibrate_by_group()`](https://amjed-droid.github.io/riskcontrol/reference/calibrate_by_group.md) | Group-conditional (Mondrian) risk control | The chosen method’s guarantee holds within every group, not only on average |
| [`ltt_calibrate_multi()`](https://amjed-droid.github.io/riskcontrol/reference/ltt_calibrate_multi.md) | Learn then Test, multiple risks | Every certified value controls all risks at their target levels simultaneously, with probability at least `1 - delta` |

## Input convention

All functions take a matrix of calibration losses: rows are calibration
observations, columns correspond to candidate values of the tuning
parameter `lambda`, ordered from the most aggressive (least
conservative) to the safest (most conservative). Losses must lie in
`[0, B]`. For
[`crc_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/crc_calibrate.md)
and
[`rcps_calibrate()`](https://amjed-droid.github.io/riskcontrol/reference/rcps_calibrate.md)
each row must additionally be non-increasing in `lambda`.

## Example

``` r
lambda <- seq(0.5, 1, by = 0.05)
set.seed(1)
scores <- runif(500)
# Loss 1 if the latent score exceeds lambda, else 0.
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))

crc_calibrate(losses, lambda, alpha = 0.1)
rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
              method = "fixed_sequence")
```

Loss-matrix helpers return objects the calibrators accept directly, with
no manual unpacking:

``` r
lm <- loss_matrix_multilabel(scores, y, loss = "fnr")
crc_calibrate(lm, alpha = 0.1)
ltt_calibrate_multi(list(fnr = lm,
                         fdr = loss_matrix_multilabel(scores, y,
                                                      loss = "fdr")),
                    alpha = c(0.1, 0.2), method = "holm")
```

Before calibrating, `diagnose_calibration(losses, lambda, alpha = 0.1)`
checks the input against each method’s assumptions and reports whether
each method would find a feasible value.

Each result includes a table with the empirical risk (and the relevant
adjusted risk, upper bound or p-value) at every grid value, so the
selection can be audited.

## Status

Development version 0.1.0.9000. Not yet on CRAN. RCPS uses the
Waudby-Smith–Ramdas bound by default (recommended by Bates et al. for
bounded losses), with Hoeffding and empirical Bernstein bounds available
for comparison. Learn then Test supports the tighter binary
Hoeffding-Bentkus p-value and several simultaneous risks. Loss-matrix
helpers build the calibration matrix for multi-class, multi-label
(FNR/FDR) and binary (FNR/FPR) classification and for regression
intervals. See the vignette for a guided tour comparing the three
guarantees. A systematic real-data study (500 repeated splits of four
real datasets: Pima diabetes, AIDS2, forensic glass and Boston housing)
lives in `simulations/`, with script, summary results and a rendered
report; it is excluded from the package build.

## References

- Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster, T.
  (2024). Conformal Risk Control. ICLR 2024. arXiv:2208.02814.
- Bates, S., Angelopoulos, A. N., Lei, L., Malik, J. and Jordan, M. I.
  (2021). Distribution-Free, Risk-Controlling Prediction Sets.
  arXiv:2101.02703.
- Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I. and
  Lei, L. (2022). Learn then Test: Calibrating Predictive Algorithms to
  Achieve Risk Control. arXiv:2110.01052.
- Waudby-Smith, I. and Ramdas, A. (2024). Estimating Means of Bounded
  Random Variables by Betting. JRSS-B, 86(1), 1–27.

## License

MIT (c) Ahmed Sattar Jabbar.
