test_that("diagnosis reports ok for a well-formed problem", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(500)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  d <- diagnose_calibration(losses, lambda, alpha = 0.1)
  expect_s3_class(d, "riskcontrol_diagnosis")
  expect_true(all(d$checks$status == "ok"))
  expect_true(d$monotone)
  expect_true(d$binary)
  expect_output(print(d), "Calibration diagnosis")
})

test_that("diagnosis flags non-monotone rows and small samples", {
  lambda <- c(0, 1)
  losses <- rbind(c(0, 1), c(1, 0), c(0, 0))
  d <- diagnose_calibration(losses, lambda, alpha = 0.1)
  mono <- d$checks[d$checks$check == "monotonicity", ]
  expect_equal(mono$status, "warning")
  expect_false(d$monotone)
  size <- d$checks[d$checks$check == "calibration size", ]
  expect_equal(size$status, "warning")
})

test_that("diagnosis flags out-of-range losses without erroring", {
  d <- diagnose_calibration(matrix(c(0, 2), nrow = 1), c(0, 1),
                            alpha = 0.1)
  rng <- d$checks[d$checks$check == "loss range", ]
  expect_equal(rng$status, "problem")
})
