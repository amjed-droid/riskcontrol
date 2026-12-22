test_that("rcps_calibrate applies the Hoeffding margin", {
  # n = 100, delta = 0.1: margin = sqrt(log(10) / 200) = 0.1073.
  # Empirical risks 0.20, 0.05, 0.01 give upper bounds
  # 0.307, 0.157, 0.117, so only the last value is below alpha = 0.15.
  losses <- matrix(rep(c(0.20, 0.05, 0.01), each = 100), nrow = 100)
  fit <- rcps_calibrate(losses, c(0.1, 0.2, 0.3),
                        alpha = 0.15, delta = 0.1, bound = "hoeffding")
  expect_true(fit$feasible)
  expect_equal(fit$lambda_hat, 0.3)
  expect_equal(fit$table$upper_bound,
               c(0.20, 0.05, 0.01) + sqrt(log(10) / 200))
})

test_that("WSR bound is the default and adapts to low variance", {
  # Constant loss 0.05: the true risk is known almost exactly, so the WSR
  # upper bound should sit just above 0.05, far below the Hoeffding bound
  # 0.05 + sqrt(log(10) / 1000) = 0.098.
  losses <- matrix(0.05, nrow = 500, ncol = 1)
  fit <- rcps_calibrate(losses, 0.5, alpha = 0.1, delta = 0.1)
  expect_equal(fit$bound, "wsr")
  expect_true(fit$feasible)
  expect_gt(fit$table$upper_bound, 0.05)
  expect_lt(fit$table$upper_bound, 0.07)
})

test_that("WSR bound handles all-zero and all-one losses", {
  fit0 <- rcps_calibrate(matrix(0, nrow = 100, ncol = 1), 0.5,
                         alpha = 0.1, delta = 0.1)
  # Tighter than the Hoeffding bound sqrt(log(10) / 200) = 0.107.
  expect_gt(fit0$table$upper_bound, 0)
  expect_lt(fit0$table$upper_bound, 0.107)

  fit1 <- rcps_calibrate(matrix(1, nrow = 100, ncol = 1), 0.5,
                         alpha = 0.5, delta = 0.1)
  expect_equal(fit1$table$upper_bound, 1)
  expect_false(fit1$feasible)
})

test_that("WSR bound scales with B and selects no later than Hoeffding", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(500)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  fit_wsr <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
  fit_hoef <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
                             bound = "hoeffding")
  expect_true(fit_wsr$feasible)
  expect_lte(fit_wsr$lambda_hat, fit_hoef$lambda_hat)
  expect_true(all(fit_wsr$table$upper_bound >=
                    fit_wsr$table$empirical_risk - 1e-9))

  fit_scaled <- rcps_calibrate(2 * losses, lambda, alpha = 0.2,
                               delta = 0.1, B = 2)
  expect_equal(fit_scaled$table$upper_bound,
               2 * fit_wsr$table$upper_bound, tolerance = 1e-6)
  expect_equal(fit_scaled$lambda_hat, fit_wsr$lambda_hat)
})

test_that("rcps_calibrate rejects non-monotone losses", {
  losses <- cbind(
    c(rep(1, 1), rep(0, 99)),
    c(rep(1, 20), rep(0, 80)),
    c(rep(1, 1), rep(0, 99))
  )
  expect_error(rcps_calibrate(losses, c(0.1, 0.2, 0.3), 0.15, 0.1),
               "non-increasing")
})

test_that("rcps_calibrate abstains when nothing certifies", {
  losses <- matrix(rep(c(0.5, 0.4), each = 20), nrow = 20)
  fit <- rcps_calibrate(losses, c(0.1, 0.2), alpha = 0.1, delta = 0.1)
  expect_false(fit$feasible)
  expect_true(is.na(fit$lambda_hat))
})
