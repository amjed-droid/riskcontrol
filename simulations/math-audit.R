#!/usr/bin/env Rscript
# Independent mathematical audit of riskcontrol.
#
# This script does not reuse the package's internal helpers where an
# independent check is possible:
#   1. Exact enumeration for CRC / RCPS / LTT on small Bernoulli problems
#      (no Monte Carlo error: every calibration sample is enumerated with
#      its exact probability).
#   2. Hoeffding-Bentkus p-value validity under the null boundary, for
#      Bernoulli and continuous (Beta) losses, by simulation.
#   3. WSR upper bound coverage for several loss distributions.
#   4. Holm/Bonferroni rejection sets against stats::p.adjust.
#   5. Loss-matrix helpers against naive per-observation loops.
# Run from the package root with the package installed:
#   Rscript simulations/math-audit.R

suppressPackageStartupMessages(library(riskcontrol))
set.seed(20261223)
fail <- 0L
check <- function(name, ok, detail = "") {
  cat(sprintf("[%s] %s %s\n", if (ok) "PASS" else "FAIL", name, detail))
  if (!ok) fail <<- fail + 1L
}

## ---- 1. Exact enumeration, Bernoulli losses ---------------------------
# Latent score S ~ Bernoulli(p); loss at lambda is 1{S > lambda} with
# lambda in {0, 1}, so R(0) = p and R(1) = 0. Calibration sample of size
# n: losses are (X_i, 0) with X_i ~ Bernoulli(p). Enumerate k = sum X_i
# with exact binomial probabilities.
exact_bernoulli <- function(n, p, alpha, delta) {
  ks <- 0:n
  prob <- dbinom(ks, n, p)
  crc_test_loss <- 0   # E[test loss at lambda_hat]
  rcps_bad <- 0        # P(lambda_hat = 0 and R(0) > alpha)
  ltt_bad <- 0         # P(0 certified and R(0) > alpha), each method
  ltt_bad_holm <- 0
  for (k in ks) {
    losses <- cbind(c(rep(1, k), rep(0, n - k)), 0)
    lam <- c(0, 1)
    crc <- crc_calibrate(losses, lam, alpha)
    crc_test_loss <- crc_test_loss +
      prob[k + 1] * if (crc$lambda_hat == 0) p else 0
    rcps <- rcps_calibrate(losses, lam, alpha, delta)
    if (isTRUE(rcps$lambda_hat == 0) && p > alpha)
      rcps_bad <- rcps_bad + prob[k + 1]
    for (m in c("fixed_sequence", "holm")) {
      ltt <- ltt_calibrate(losses, lam, alpha, delta, method = m)
      if (0 %in% ltt$certified && p > alpha) {
        if (m == "holm") ltt_bad_holm <- ltt_bad_holm + prob[k + 1]
        else ltt_bad <- ltt_bad + prob[k + 1]
      }
    }
  }
  list(crc = crc_test_loss, rcps_bad = rcps_bad,
       ltt_bad = ltt_bad, ltt_bad_holm = ltt_bad_holm)
}
for (n in c(10, 30, 100)) for (alpha in c(0.1, 0.2)) {
  for (p in c(0.05, 0.1, 0.15, 0.3, 0.5)) {
    r <- exact_bernoulli(n, p, alpha, delta = 0.1)
    check(sprintf("exact CRC  n=%d alpha=%.1f p=%.2f", n, alpha, p),
          r$crc <= alpha + 1e-12, sprintf("E[test loss]=%.5f", r$crc))
    check(sprintf("exact RCPS n=%d alpha=%.1f p=%.2f", n, alpha, p),
          r$rcps_bad <= 0.1 + 1e-12,
          sprintf("P(bad certify)=%.5f", r$rcps_bad))
    check(sprintf("exact LTT  n=%d alpha=%.1f p=%.2f", n, alpha, p),
          r$ltt_bad <= 0.1 + 1e-12 && r$ltt_bad_holm <= 0.1 + 1e-12,
          sprintf("P(bad certify) fs=%.5f holm=%.5f",
                  r$ltt_bad, r$ltt_bad_holm))
  }
}

## ---- 2. HB p-value validity at the null boundary ----------------------
# Under H: E[L] = alpha (boundary), a valid p-value satisfies
# P(p <= delta) <= delta. Bernoulli and Beta losses, several n.
for (n in c(20, 100, 500)) for (alpha in c(0.05, 0.1, 0.3)) {
  reps <- 20000
  for (dist in c("bernoulli", "beta")) {
    rhat <- if (dist == "bernoulli") {
      rbinom(reps, n, alpha) / n
    } else {
      # Beta with mean alpha, concentration 5.
      rowMeans(matrix(rbeta(reps * n, alpha * 5, (1 - alpha) * 5),
                      nrow = reps))
    }
    pv <- hb_pvalue(rhat, n, alpha)
    rate <- mean(pv <= 0.1)
    se <- sqrt(0.1 * 0.9 / reps)
    check(sprintf("HB validity n=%d alpha=%.2f %s", n, alpha, dist),
          rate <= 0.1 + 3 * se, sprintf("P(p<=0.1)=%.4f", rate))
  }
}

## ---- 3. WSR bound coverage --------------------------------------------
# One lambda column; the bound must exceed the true mean with
# probability >= 1 - delta. Checked through rcps_calibrate's table.
wsr_ucb <- function(x, delta) {
  rcps_calibrate(cbind(x, 0), c(0, 1), alpha = 0.99, delta = delta)$table$upper_bound[1]
}
for (n in c(30, 200)) {
  reps <- 4000
  dists <- list(
    bernoulli_0.1 = function() rbinom(n, 1, 0.1),
    beta_mean_0.3 = function() rbeta(n, 1.5, 3.5),
    constant_0.05 = function() rep(0.05, n),
    two_point     = function() sample(c(0, 0.8), n, TRUE, c(0.9, 0.1))
  )
  means <- c(0.1, 0.3, 0.05, 0.08)
  for (j in seq_along(dists)) {
    cover <- mean(replicate(reps, wsr_ucb(dists[[j]](), 0.1) >= means[j]))
    se <- sqrt(0.9 * 0.1 / reps)
    check(sprintf("WSR coverage n=%d %s", n, names(dists)[j]),
          cover >= 0.9 - 3 * se, sprintf("coverage=%.4f", cover))
  }
}

## ---- 4. Holm / Bonferroni vs stats::p.adjust --------------------------
for (trial in 1:200) {
  m <- sample(1:30, 1)
  p <- runif(m)^2
  delta <- 0.1
  holm_rej <- p.adjust(p, "holm") <= delta
  bonf_rej <- p.adjust(p, "bonferroni") <= delta
  # Recover the package's rejection sets through ltt_calibrate by using
  # losses whose HB p-values equal p is awkward; instead test the
  # internal rule directly if available.
  rule <- getFromNamespace(".ltt_reject", "riskcontrol")
  stopifnot(identical(unname(rule(p, delta, "holm")), unname(holm_rej)))
  stopifnot(identical(unname(rule(p, delta, "bonferroni")),
                      unname(bonf_rej)))
}
check("Holm/Bonferroni match stats::p.adjust (200 random p-vectors)", TRUE)

## ---- 5. Loss matrices vs naive loops ----------------------------------
set.seed(7)
scores <- matrix(runif(50 * 4), 50, 4,
                 dimnames = list(NULL, c("a", "b", "c", "d")))
y <- sample(letters[1:4], 50, TRUE)
lam <- seq(0, 1, by = 0.1)
lm1 <- loss_matrix_classification(scores, y, lam)
naive <- sapply(lam, function(l) {
  apply(scores, 1, function(s) 0) # placeholder replaced below
})
naive <- matrix(NA_real_, 50, length(lam))
for (i in 1:50) for (j in seq_along(lam)) {
  set <- colnames(scores)[scores[i, ] >= 1 - lam[j]]
  naive[i, j] <- as.numeric(!(y[i] %in% set))
}
check("classification loss matrix = naive loop",
      isTRUE(all.equal(unname(lm1$losses), naive)))

ybin <- matrix(rbinom(50 * 5, 1, 0.3), 50, 5)
sml <- matrix(runif(50 * 5), 50, 5)
for (loss in c("fnr", "fdr")) {
  lm2 <- loss_matrix_multilabel(sml, ybin, lam, loss = loss)
  naive <- matrix(NA_real_, 50, length(lam))
  for (i in 1:50) for (j in seq_along(lam)) {
    pred <- sml[i, ] >= 1 - lam[j]
    naive[i, j] <- if (loss == "fnr") {
      if (sum(ybin[i, ]) == 0) 0
      else sum(ybin[i, ] == 1 & !pred) / sum(ybin[i, ])
    } else {
      if (sum(pred) == 0) 0
      else sum(pred & ybin[i, ] == 0) / sum(pred)
    }
  }
  check(sprintf("multilabel %s loss matrix = naive loop", loss),
        isTRUE(all.equal(unname(lm2$losses), naive)))
}

s1 <- runif(80); y1 <- rbinom(80, 1, 0.4)
for (loss in c("fnr", "fpr")) {
  lm3 <- loss_matrix_binary(s1, y1, lam, loss = loss)
  naive <- matrix(NA_real_, 80, length(lam))
  for (i in 1:80) for (j in seq_along(lam)) {
    pred <- s1[i] >= 1 - lam[j]
    naive[i, j] <- if (loss == "fnr") as.numeric(y1[i] == 1 & !pred)
                   else as.numeric(y1[i] == 0 & pred)
  }
  check(sprintf("binary %s loss matrix = naive loop", loss),
        isTRUE(all.equal(unname(lm3$losses), naive)))
}

pred <- rnorm(60); yy <- pred + rnorm(60)
lamr <- seq(0, 3, by = 0.25)
lm4 <- loss_matrix_regression(yy, lamr, pred = pred)
naive <- outer(yy - pred, lamr, function(e, l) as.numeric(abs(e) > l))
check("regression loss matrix = naive loop",
      isTRUE(all.equal(unname(lm4$losses), naive)))

cat(sprintf("\nAudit finished: %d failure(s).\n", fail))
if (fail > 0) quit(status = 1)
