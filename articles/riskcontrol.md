# Distribution-free risk control with riskcontrol

## The problem: a threshold with a guarantee

Many predictive systems end with a one-parameter decision rule: include
a label in the prediction set if its score exceeds a threshold, widen a
prediction interval by some amount, flag a case for review if a risk
score is high enough. The parameter, call it $`\lambda`$, trades off two
errors. Making prediction sets larger (increasing $`\lambda`$) misses
fewer true labels but returns less informative sets. The practical
question is:

> How large must $`\lambda`$ be so that the expected loss on future data
> — the *risk* $`R(\lambda) = E[L(Y, T_\lambda(X))]`$ — stays below a
> target level $`\alpha`$ that I choose?

Choosing $`\lambda`$ so that the *empirical* risk on a calibration set
equals $`\alpha`$ is not enough: the empirical risk is a noisy estimate,
so the true risk exceeds $`\alpha`$ about half of the time. The three
methods in this package — conformal risk control (CRC), risk-controlling
prediction sets (RCPS) and Learn then Test (LTT) — all use a held-out
calibration set to choose $`\lambda`$ with a finite-sample,
distribution-free guarantee. They differ in what exactly is guaranteed:

| Method | Guarantee | Assumptions on the loss |
|----|----|----|
| CRC (`crc_calibrate`) | $`E[L_{n+1}(\hat\lambda)] \le \alpha`$: expected loss on the next observation, averaging over calibration and test data | monotone non-increasing in $`\lambda`$, bounded in $`[0, B]`$; exchangeable data |
| RCPS (`rcps_calibrate`) | $`P(R(\hat\lambda) \le \alpha) \ge 1 - \delta`$: with high probability over the calibration set, the true risk is below $`\alpha`$ | monotone, bounded; i.i.d. data |
| LTT (`ltt_calibrate`) | $`P(R(\lambda) \le \alpha \text{ for all certified } \lambda) \ge 1 - \delta`$ | bounded only — **no monotonicity needed**; i.i.d. data |

Two parameters recur. $`\alpha`$ is the risk level you are willing to
tolerate (for example, a false negative rate of 10%). $`\delta`$, used
by RCPS and LTT, is the probability that the guarantee itself fails
because the calibration set was unlucky; 0.1 is a common choice. CRC has
no $`\delta`$ because its guarantee is in expectation rather than with
high probability, which also makes it the least conservative of the
three.

All three functions take the same input: a matrix of calibration losses
whose rows are calibration observations and whose columns correspond to
a grid of candidate $`\lambda`$ values, ordered from least to most
conservative. The `loss_matrix_*()` helpers build this matrix for common
tasks, and everything else in the package works with the matrix
directly, so any bounded loss you can compute on calibration data can be
controlled.

## A running example: multi-label tagging

Suppose a model assigns probabilities to $`K = 10`$ possible tags for
each document, and we return every tag whose score is at least
$`1 - \lambda`$. We want to miss at most 10% of the true tags on
average, i.e. control the false negative rate (FNR) at $`\alpha = 0.1`$.
We simulate calibration data from a model that is informative but
imperfect, plus a large test set to see what the chosen $`\lambda`$
actually delivers.

``` r
library(riskcontrol)

label_effect <- rnorm(10, sd = 0.8)  # fixed across all samples
simulate_tags <- function(n, K = 10) {
  # Latent document quality makes some documents harder than others.
  quality <- rnorm(n, sd = 0.7)
  true_prob <- plogis(outer(quality, label_effect, `+`) - 0.4)
  y <- matrix(rbinom(n * K, 1, true_prob), nrow = n, ncol = K)
  # Scores: the true probabilities seen through noise.
  scores <- plogis(qlogis(true_prob) + matrix(rnorm(n * K, sd = 0.9),
                                              nrow = n, ncol = K))
  list(scores = scores, y = y)
}

cal <- simulate_tags(1000)
test <- simulate_tags(5000)

lm_fnr <- loss_matrix_multilabel(cal$scores, cal$y, loss = "fnr")
lm_fnr
#> Calibration loss matrix: multi-label task, fnr loss
#>   observations : 1000 
#>   lambda values:101 (0 to 1)
#>   loss range   : [0, 1], non-increasing in lambda
```

The empirical FNR decreases with $`\lambda`$, as it must: larger sets
miss fewer true tags.

``` r
plot(lm_fnr$lambda, empirical_risk(lm_fnr$losses), type = "l", lwd = 2,
     xlab = expression(lambda), ylab = "Empirical FNR on calibration data",
     main = "Empirical risk curve")
abline(h = 0.1, lty = 2, col = "red")
```

![](riskcontrol_files/figure-html/risk-curve-1.png)

## Conformal risk control: guarantee in expectation

CRC chooses the smallest $`\lambda`$ whose *corrected* empirical risk is
below $`\alpha`$:

``` math
\hat\lambda = \inf\left\{\lambda :
\frac{n}{n+1}\hat R_n(\lambda) + \frac{B}{n+1} \le \alpha\right\},
```

where $`\hat R_n`$ is the empirical risk and $`B`$ bounds the loss. The
correction terms are what turn a plug-in choice into the guarantee
$`E[L_{n+1}(\hat\lambda)] \le \alpha`$, valid under exchangeability
alone (Angelopoulos, Bates, Fisch, Lei and Schuster, 2024). Note the
guarantee is about the expected loss of the *next* observation,
averaging over both the calibration set and that observation — a
particular calibration set can still lead to a $`\hat\lambda`$ whose
true risk exceeds $`\alpha`$.

``` r
fit_crc <- crc_calibrate(lm_fnr$losses, lm_fnr$lambda, alpha = 0.1)
fit_crc
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 1000 
#>   lambda_hat        : 0.86
```

How does this $`\hat\lambda`$ do on the test set? We rebuild the loss
matrix on test data and read off the realised FNR at the chosen column.

``` r
test_fnr <- loss_matrix_multilabel(test$scores, test$y, loss = "fnr")
empirical_risk(test_fnr$losses)[fit_crc$index]
#> [1] 0.0926331
```

The realised test FNR is close to, and typically a little below, the
target 0.1 — exactly the behaviour the expectation guarantee describes.

## RCPS: guarantee with high probability

RCPS strengthens the statement: with probability at least $`1 - \delta`$
over the calibration set, the *true* risk of the chosen rule is at most
$`\alpha`$ (Bates, Angelopoulos, Lei, Malik and Jordan, 2021). It does
this by replacing the empirical risk with an upper confidence bound
$`\hat R^+(\lambda)`$ and requiring the bound to stay below $`\alpha`$
at $`\hat\lambda`$ and at every more conservative grid value. The price
of the stronger guarantee is a larger $`\hat\lambda`$.

The default bound is the Waudby-Smith–Ramdas (WSR) hedged capital bound,
which adapts to the variance of the loss and is the bound Bates et al.
recommend for bounded losses. The classical Hoeffding bound,
$`\hat R^+(\lambda) = \hat R_n(\lambda) + B\sqrt{\log(1/\delta)/(2n)}`$,
ignores the variance and is included for comparison.

``` r
fit_rcps <- rcps_calibrate(lm_fnr$losses, lm_fnr$lambda,
                           alpha = 0.1, delta = 0.1)
fit_rcps
#> Risk-controlling prediction sets (Waudby-Smith-Ramdas bound)
#>   target risk alpha : 0.1 
#>   delta             : 0.1 
#>   calibration n     : 1000 
#>   lambda_hat        : 0.86
fit_hoeffding <- rcps_calibrate(lm_fnr$losses, lm_fnr$lambda,
                                alpha = 0.1, delta = 0.1,
                                bound = "hoeffding")
fit_hoeffding$lambda_hat
#> [1] 0.88
```

``` r
tab <- fit_rcps$table
plot(tab$lambda, tab$empirical_risk, type = "l", lwd = 2,
     ylim = range(tab$empirical_risk, tab$upper_bound),
     xlab = expression(lambda), ylab = "FNR",
     main = "Empirical risk and WSR upper confidence bound")
lines(tab$lambda, tab$upper_bound, lwd = 2, col = "blue")
abline(h = 0.1, lty = 2, col = "red")
abline(v = fit_rcps$lambda_hat, lty = 3)
legend("topright", c("Empirical risk", "WSR upper bound", "Target alpha"),
       col = c("black", "blue", "red"), lty = c(1, 1, 2), lwd = 2,
       bty = "n")
```

![](riskcontrol_files/figure-html/rcps-plot-1.png)

The gap between the two curves is the price of certainty about the
calibration sample. When the loss variance is small the WSR bound is
much tighter than Hoeffding: for a constant loss of 0.05 with
$`n = 500`$ and $`\delta = 0.1`$, the WSR upper bound is about 0.055
where Hoeffding gives about 0.098. In extreme cases Hoeffding cannot
certify anything at all — its margin $`\sqrt{\log(1/\delta)/(2n)}`$
alone can exceed a small $`\alpha`$ — while WSR still can, because it
learns from the data that the loss barely varies.

If no grid value certifies the bound, RCPS abstains rather than
guessing: `lambda_hat` is `NA` and `feasible` is `FALSE`. The remedies
are more calibration data, a larger $`\alpha`$, or a larger $`\delta`$.

``` r
small <- simulate_tags(40)
lm_small <- loss_matrix_multilabel(small$scores, small$y, loss = "fnr")
rcps_calibrate(lm_small$losses, lm_small$lambda, alpha = 0.05,
               delta = 0.05)
#> Risk-controlling prediction sets (Waudby-Smith-Ramdas bound)
#>   target risk alpha : 0.05 
#>   delta             : 0.05 
#>   calibration n     : 40 
#>   lambda_hat        : none (no grid value certifies the bound;
#>                       collect more calibration data or relax
#>                       alpha or delta)
```

## Learn then Test: no monotonicity required

LTT reframes calibration as multiple hypothesis testing. For each grid
value it tests $`H_\lambda: R(\lambda) > \alpha`$ with a
Hoeffding–Bentkus p-value, then applies a family-wise error rate
procedure — Bonferroni, Holm, or fixed-sequence testing — at level
$`\delta`$. Every certified $`\lambda`$ simultaneously satisfies
$`R(\lambda) \le \alpha`$ with probability at least $`1 - \delta`$, so
any of them may be chosen (Angelopoulos, Bates, Candès, Jordan and Lei,
2022).

Because LTT needs no monotonicity, it is the tool for losses like the
false discovery rate (FDR, one minus precision), which *increase* as
prediction sets grow and are not monotone in either direction. Here we
certify values of $`\lambda`$ whose FDR is at most 0.3. Note that
smaller $`\lambda`$ means smaller, more precise sets, so we expect a
range of small $`\lambda`$ values to be certified; `lambda_hat` reports
the first certified value in grid order, and the full certified set is
in the result.

``` r
lm_fdr <- loss_matrix_multilabel(cal$scores, cal$y, loss = "fdr")
fit_ltt <- ltt_calibrate(lm_fdr$losses, lm_fdr$lambda, alpha = 0.3,
                         delta = 0.1, method = "holm")
fit_ltt
#> Learn then Test (holm)
#>   target risk alpha : 0.3 
#>   delta (FWER)      : 0.1 
#>   calibration n     : 1000 
#>   certified lambda  : 0.00, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28 
#>   lambda_hat        : 0 (first certified)
range(fit_ltt$certified)
#> [1] 0.00 0.28
```

For monotone losses, fixed-sequence testing is the most powerful LTT
variant: it tests from the safest (most conservative) end of the grid
towards more aggressive values and stops at the first failure, spending
the full $`\delta`$ at each step. On the FNR example it certifies a
suffix of the grid:

``` r
fit_ltt_fnr <- ltt_calibrate(lm_fnr$losses, lm_fnr$lambda, alpha = 0.1,
                             delta = 0.1, method = "fixed_sequence")
fit_ltt_fnr
#> Learn then Test (fixed_sequence)
#>   target risk alpha : 0.1 
#>   delta (FWER)      : 0.1 
#>   calibration n     : 1000 
#>   certified lambda  : 0.87, 0.88, 0.89, 0.90, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.00 
#>   lambda_hat        : 0.87 (first certified)
```

``` r
tab <- fit_ltt_fnr$table
plot(tab$lambda, tab$p_value, type = "l", lwd = 2, log = "y",
     xlab = expression(lambda), ylab = "Hoeffding-Bentkus p-value",
     main = "LTT p-values for the FNR example")
abline(h = 0.1, lty = 2, col = "red")
```

![](riskcontrol_files/figure-html/ltt-plot-1.png)

## Comparing the three guarantees empirically

The guarantees are statements about repeated calibration, so let us
check them by simulation. With a smaller calibration set ($`n = 200`$)
we repeat the whole procedure 200 times and record, for CRC, the
realised risk of the chosen rule (which should average at most
$`\alpha`$), and for RCPS and LTT how often the true risk of the chosen
$`\lambda`$ exceeds $`\alpha`$ (which should happen in at most a
fraction $`\delta`$ of repetitions). The “true” risk of each grid value
is estimated once from a very large sample.

``` r
big <- simulate_tags(50000)
true_risk <- empirical_risk(
  loss_matrix_multilabel(big$scores, big$y, loss = "fnr")$losses)

reps <- 200
crc_risk <- rcps_violation <- ltt_violation <- numeric(reps)
for (r in seq_len(reps)) {
  d <- simulate_tags(200)
  lm <- loss_matrix_multilabel(d$scores, d$y, loss = "fnr")
  f_crc <- crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
  f_rcps <- rcps_calibrate(lm$losses, lm$lambda, alpha = 0.1, delta = 0.1)
  f_ltt <- ltt_calibrate(lm$losses, lm$lambda, alpha = 0.1, delta = 0.1,
                         method = "fixed_sequence")
  crc_risk[r] <- true_risk[f_crc$index]
  rcps_violation[r] <- f_rcps$feasible && true_risk[f_rcps$index] > 0.1
  ltt_violation[r] <- f_ltt$feasible && true_risk[f_ltt$index] > 0.1
}
c(CRC_mean_risk = mean(crc_risk),
  RCPS_violation_rate = mean(rcps_violation),
  LTT_violation_rate = mean(ltt_violation))
#>       CRC_mean_risk RCPS_violation_rate  LTT_violation_rate 
#>          0.09260525          0.05500000          0.00000000
```

The CRC mean risk sits at or below $`\alpha = 0.1`$, and the RCPS and
LTT violation rates are below $`\delta = 0.1`$ — in fact well below,
because all three procedures are somewhat conservative at this sample
size. That conservatism is the cost of a guarantee that holds for
*every* distribution, with no modelling assumptions.

## Other tasks

The same workflow applies to the other helpers. Multi-class
classification controls the miscoverage rate of prediction sets
$`\{k: \text{score}_k \ge 1 - \lambda\}`$:

``` r
set.seed(2)
n <- 800
true_class <- sample(1:4, n, replace = TRUE)
scores <- matrix(runif(n * 4), nrow = n, ncol = 4)
scores[cbind(seq_len(n), true_class)] <-
  scores[cbind(seq_len(n), true_class)] + 1.2
scores <- scores / rowSums(scores)
lm_cls <- loss_matrix_classification(scores, true_class)
crc_calibrate(lm_cls$losses, lm_cls$lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 800 
#>   lambda_hat        : 0.58
```

Binary classification controls missed positives (or, with
`loss = "fpr"`, false alarms — a non-monotone loss for LTT). To control
the false negative rate *among positives*, calibrate on positive cases
only:

``` r
set.seed(3)
scores <- runif(1000)
y <- rbinom(1000, 1, scores)
lm_bin <- loss_matrix_binary(scores[y == 1], y[y == 1], loss = "fnr")
crc_calibrate(lm_bin$losses, lm_bin$lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 525 
#>   lambda_hat        : 0.7
```

Regression controls the miscoverage of intervals
$`[\text{pred} - \lambda, \text{pred} + \lambda]`$, or of base intervals
from quantile regression expanded by $`\lambda`$ on each side:

``` r
set.seed(4)
y <- rnorm(1000)
pred <- y + rnorm(1000, sd = 0.6)
lm_reg <- loss_matrix_regression(y, lambda = seq(0, 2.5, by = 0.01),
                                 pred = pred)
crc_calibrate(lm_reg$losses, lm_reg$lambda, alpha = 0.1)
#> Conformal risk control
#>   target risk alpha : 0.1 
#>   calibration n     : 1000 
#>   lambda_hat        : 0.99
```

And any other bounded loss can be supplied directly as a matrix — for
example a cost-weighted loss, a selective-classification error, or a
loss defined by a domain-specific rule — as long as the rows are
calibration observations and the columns follow the $`\lambda`$ grid.

## Choosing $`\alpha`$, $`\delta`$ and the grid

- **$`\alpha`$ is a decision, not a statistical quantity.** It encodes
  how much loss the application tolerates. The methods then find the
  least conservative rule meeting it; they cannot tell you what
  $`\alpha`$ should be.
- **$`\delta`$ prices certainty.** Smaller $`\delta`$ (say 0.01 instead
  of 0.1) demands more calibration data or a more conservative
  $`\hat\lambda`$. With small calibration sets, RCPS and LTT may abstain
  entirely at strict $`\delta`$.
- **Grid resolution is nearly free.** A finer grid can only improve the
  chosen $`\lambda`$ for CRC and RCPS. For LTT with Bonferroni or Holm,
  a finer grid means more hypotheses and a harsher correction;
  fixed-sequence testing does not pay this price, which is another
  reason to prefer it for monotone losses.
- **Calibration data must be held out.** The guarantees assume the
  calibration observations were not used to train the underlying model,
  and that future data come from the same distribution (exchangeability
  for CRC, i.i.d. for RCPS and LTT). Distribution shift, dependence
  between calibration points, or tuning the model on the calibration set
  all void the guarantees.
- **The guarantee is marginal, not conditional.** Risk is controlled on
  average over the population, not within every subgroup or for every
  individual. If a subgroup needs its own guarantee, calibrate on that
  subgroup’s data separately (and budget enough calibration points for
  it).

## References

- Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster, T.
  (2024). Conformal Risk Control. *International Conference on Learning
  Representations*. arXiv:2208.02814.
- Bates, S., Angelopoulos, A. N., Lei, L., Malik, J. and Jordan, M. I.
  (2021). Distribution-Free, Risk-Controlling Prediction Sets.
  arXiv:2101.02703.
- Angelopoulos, A. N., Bates, S., Candès, E. J., Jordan, M. I. and
  Lei, L. (2022). Learn then Test: Calibrating Predictive Algorithms to
  Achieve Risk Control. arXiv:2110.01052.
- Waudby-Smith, I. and Ramdas, A. (2024). Estimating Means of Bounded
  Random Variables by Betting. *Journal of the Royal Statistical
  Society: Series B*, 86(1), 1–27.
