test_that("hb_pvalue matches hand-computed values", {
  # risk_hat = 0, n = 100, alpha = 0.1:
  # Hoeffding part is 0.9^100; Bentkus part is e * 0.9^100, so the
  # minimum is 0.9^100.
  expect_equal(hb_pvalue(0, n = 100, alpha = 0.1), 0.9^100)
  # Empirical risk at or above alpha gives no evidence against the null.
  expect_equal(hb_pvalue(0.1, n = 100, alpha = 0.1), 1)
  expect_equal(hb_pvalue(0.3, n = 100, alpha = 0.1), 1)
  # Vectorised, decreasing in the empirical risk.
  p <- hb_pvalue(c(0.02, 0.05, 0.09), n = 500, alpha = 0.1)
  expect_length(p, 3)
  expect_true(all(diff(p) > 0))
  expect_true(all(p >= 0 & p <= 1))
})

test_that("multiple-testing rules reject as expected", {
  reject <- riskcontrol:::.ltt_reject
  p <- c(0.001, 0.04, 0.20)
  # Bonferroni threshold 0.1 / 3 = 0.0333.
  expect_equal(reject(p, 0.1, "bonferroni"), c(TRUE, FALSE, FALSE))
  # Holm thresholds 0.0333, 0.05, 0.1 in ordered order.
  expect_equal(reject(p, 0.1, "holm"), c(TRUE, TRUE, FALSE))
  # Fixed sequence stops at the first failure, even if a later p-value
  # is tiny.
  expect_equal(reject(c(0.01, 0.50, 0.001), 0.1, "fixed_sequence"),
               c(TRUE, FALSE, FALSE))
  expect_equal(reject(c(0.01, 0.02, 0.03), 0.1, "fixed_sequence"),
               c(TRUE, TRUE, TRUE))
})

test_that("ltt_calibrate certifies safe lambda values", {
  set.seed(42)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(1000)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  fit <- ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
                       method = "fixed_sequence")
  expect_true(fit$feasible)
  # True risk at lambda is 1 - lambda, so certified values must not go
  # below 0.9 in this large sample, and 0.95 should be certified.
  expect_true(all(fit$certified >= 0.9))
  expect_true(0.95 %in% fit$certified)
})

test_that("ltt_calibrate does not require monotone losses", {
  losses <- matrix(c(0, 1, 0,
                     0, 1, 0,
                     0, 0, 0,
                     0, 1, 0), nrow = 4, byrow = TRUE)
  fit <- ltt_calibrate(losses, c(0.1, 0.2, 0.3), alpha = 0.5,
                       delta = 0.5, method = "bonferroni")
  expect_s3_class(fit, "riskcontrol_ltt")
})
