test_that("Bernstein bound matches the Maurer-Pontil formula by hand", {
  set.seed(3)
  lambda <- seq(0.5, 1, by = 0.1)
  scores <- runif(200)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  res <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
                        bound = "bernstein")
  n <- 200
  expected <- colMeans(losses) +
    sqrt(2 * apply(losses, 2, var) * log(2 / 0.1) / n) +
    7 * log(2 / 0.1) / (3 * (n - 1))
  expect_equal(res$table$upper_bound, unname(expected))
  expect_error(
    rcps_calibrate(losses[1, , drop = FALSE], lambda, 0.1,
                   bound = "bernstein"),
    "at least 2"
  )
})

test_that("binary HB p-value drops the factor e and is tighter", {
  p_std <- hb_pvalue(0.02, n = 500, alpha = 0.1)
  p_bin <- hb_pvalue(0.02, n = 500, alpha = 0.1, binary = TRUE)
  expect_lt(p_bin, p_std)
  # At risk_hat = 0 the Bentkus term is the minimum:
  # standard e * (1 - alpha)^n capped at 1 vs binary (1 - alpha)^n.
  expect_equal(hb_pvalue(0, n = 100, alpha = 0.1, binary = TRUE),
               0.9^100)
  expect_error(
    ltt_calibrate(matrix(0.5, 10, 2), c(0, 1), 0.1, binary = TRUE),
    "other than 0 and B"
  )
})

test_that("multi-risk LTT certifies only values passing every risk", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(500)
  losses1 <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  losses2 <- outer(scores, lambda, function(s, l) as.numeric(s > l - 0.1))
  res <- ltt_calibrate_multi(list(a = losses1, b = losses2), lambda,
                             alpha = c(0.1, 0.2), delta = 0.1,
                             method = "holm", binary = TRUE)
  expect_true(res$feasible)
  # True risks: R1 = 1 - lambda <= 0.1 needs lambda >= 0.9;
  # R2 = 1.1 - lambda <= 0.2 needs lambda >= 0.9. Nothing below 0.85
  # (allowing sampling slack) may be certified.
  expect_true(all(res$certified >= 0.85))
  expect_true(all(c("risk_a", "p_a", "risk_b", "p_b") %in%
                    names(res$table)))
  # Single-risk multi must agree with ltt_calibrate under Bonferroni
  # only up to the extra hypotheses; with K = 1 they are identical.
  one <- ltt_calibrate_multi(list(losses1), lambda, alpha = 0.1,
                             delta = 0.1, method = "bonferroni",
                             binary = TRUE)
  single <- ltt_calibrate(losses1, lambda, alpha = 0.1, delta = 0.1,
                          method = "bonferroni", binary = TRUE)
  expect_equal(one$certified, single$certified)
})

test_that("multi-risk fixed sequence certifies a suffix", {
  set.seed(2)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(800)
  losses1 <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  losses2 <- outer(scores, lambda, function(s, l) as.numeric(s > l - 0.1))
  res <- ltt_calibrate_multi(list(losses1, losses2), lambda,
                             alpha = c(0.1, 0.2), delta = 0.1,
                             method = "fixed_sequence", binary = TRUE)
  cert <- res$table$certified
  if (any(cert)) {
    first <- which(cert)[1]
    expect_true(all(cert[first:length(cert)]))
  }
  expect_error(
    ltt_calibrate_multi(list(losses1, losses2[-1, ]), lambda,
                        alpha = c(0.1, 0.2)),
    "same number of rows"
  )
})
