test_that("prediction sets match the calibrated loss definition", {
  set.seed(6)
  scores <- matrix(runif(100 * 4), 100, 4,
                   dimnames = list(NULL, letters[1:4]))
  y <- sample(letters[1:4], 100, TRUE)
  lam <- 0.8
  sets <- prediction_sets(scores, lam)
  covered <- mapply(function(s, yi) yi %in% s, sets, y)
  lm <- loss_matrix_classification(scores, y, lambda = lam)
  expect_equal(as.numeric(!covered), unname(lm$losses[, 1]))
})

test_that("binary decisions and intervals apply lambda directly", {
  expect_equal(binary_decisions(c(0.1, 0.5, 0.9), lambda = 0.6),
               c(FALSE, TRUE, TRUE))
  expect_equal(prediction_intervals(pred = c(10, 20), lambda = 2.5),
               data.frame(lower = c(7.5, 17.5), upper = c(12.5, 22.5)))
  expect_equal(
    prediction_intervals(lambda = 1, lower = c(0, 5), upper = c(2, 9)),
    data.frame(lower = c(-1, 4), upper = c(3, 10))
  )
})

test_that("calibration results can be applied, abstentions cannot", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(500)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  fit <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
  expect_equal(binary_decisions(c(0.2, 0.9), fit),
               binary_decisions(c(0.2, 0.9), fit$lambda_hat))
  abstain <- rcps_calibrate(losses, lambda, alpha = 0.001, delta = 0.1)
  expect_false(abstain$feasible)
  expect_error(binary_decisions(0.5, abstain), "abstaining")
  expect_error(prediction_sets(matrix(0.5, 1, 2), lambda = 1.5),
               "must lie in")
})
