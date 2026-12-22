test_that("spatial weights match the spconform Gaussian kernel", {
  coords <- rbind(c(0, 0), c(1, 0), c(0, 2))
  w <- spatial_weights(coords, target = c(0, 0), bandwidth = 1)
  expect_equal(w, exp(-c(0, 1, 4) / 2))
  expect_error(spatial_weights(coords, c(0, 0), bandwidth = 0),
               "positive")
})

test_that("effective sample size measures weight concentration", {
  expect_equal(effective_sample_size(rep(1, 100)), 100)
  expect_equal(effective_sample_size(c(1, rep(0, 99))), 1)
  expect_equal(effective_sample_size(c(1, rep(0, 99)), floor = 20), 20)
})

test_that("equal weights reproduce ordinary CRC", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  losses <- outer(runif(500), lambda, function(s, l) as.numeric(s > l))
  plain <- crc_calibrate(losses, lambda, alpha = 0.1)
  weighted <- crc_calibrate_weighted(losses, lambda,
                                     weights = rep(1, 500),
                                     alpha = 0.1, test_weight = 1)
  expect_equal(weighted$lambda_hat, plain$lambda_hat)
})

test_that("local weights protect a hard region", {
  set.seed(2)
  n <- 1000
  x <- runif(n)
  coords <- cbind(x, runif(n))
  # East (x near 1) is harder: scores shifted up there.
  scores <- ifelse(x > 0.7, runif(n, 0.3, 1), runif(n, 0, 0.7))
  lambda <- seq(0.3, 1, by = 0.02)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  global <- crc_calibrate(losses, lambda, alpha = 0.1)
  w <- spatial_weights(coords, target = c(0.95, 0.5), bandwidth = 0.1)
  local <- crc_calibrate_weighted(losses, lambda, weights = w,
                                  alpha = 0.1)
  expect_gt(local$lambda_hat, global$lambda_hat)
  expect_lt(local$ess, n)
})
