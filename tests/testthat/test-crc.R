test_that("crc_calibrate selects the first lambda meeting the bound", {
  # Empirical risks 0.3, 0.1, 0 with n = 10, B = 1:
  # adjusted risks are 4/11, 2/11, 1/11 (approx. 0.364, 0.182, 0.091).
  losses <- matrix(rep(c(0.3, 0.1, 0), each = 10), nrow = 10)
  lambda <- c(0.1, 0.2, 0.3)

  fit <- crc_calibrate(losses, lambda, alpha = 0.2)
  expect_equal(fit$lambda_hat, 0.2)
  expect_true(fit$feasible)
  expect_equal(fit$table$adjusted_risk, c(4, 2, 1) / 11)

  fit_strict <- crc_calibrate(losses, lambda, alpha = 0.15)
  expect_equal(fit_strict$lambda_hat, 0.3)
})

test_that("crc_calibrate falls back to lambda_max when infeasible", {
  losses <- matrix(rep(c(0.3, 0.1, 0), each = 10), nrow = 10)
  fit <- crc_calibrate(losses, c(0.1, 0.2, 0.3), alpha = 0.05)
  expect_false(fit$feasible)
  expect_equal(fit$lambda_hat, 0.3)
})

test_that("crc_calibrate validates its inputs", {
  lambda <- c(0.1, 0.2)
  # Non-monotone row.
  expect_error(crc_calibrate(matrix(c(0, 1), nrow = 1), lambda, 0.1),
               "non-increasing")
  # Loss above B.
  expect_error(crc_calibrate(matrix(c(2, 0), nrow = 1), lambda, 0.1),
               "\\[0, B\\]")
  # Lambda not increasing.
  expect_error(crc_calibrate(matrix(c(1, 0), nrow = 1), c(0.2, 0.1), 0.1),
               "strictly increasing")
  # Alpha outside (0, B).
  expect_error(crc_calibrate(matrix(c(1, 0), nrow = 1), lambda, 1.5),
               "alpha")
})
