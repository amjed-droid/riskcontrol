test_that("harder groups get more conservative lambda", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  group <- rep(c("easy", "hard"), each = 500)
  scores <- c(runif(500, 0, 0.8), runif(500, 0.2, 1))
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  for (m in c("crc", "rcps", "ltt")) {
    res <- calibrate_by_group(losses, lambda, group, alpha = 0.1,
                              method = m)
    expect_s3_class(res, "riskcontrol_groups")
    tab <- res$table
    expect_gt(tab$lambda_hat[tab$group == "hard"],
              tab$lambda_hat[tab$group == "easy"])
  }
})

test_that("simultaneous split divides delta over groups", {
  set.seed(2)
  lambda <- seq(0.5, 1, by = 0.1)
  group <- rep(letters[1:4], each = 200)
  losses <- outer(runif(800), lambda, function(s, l) as.numeric(s > l))
  res <- calibrate_by_group(losses, lambda, group, alpha = 0.1,
                            method = "rcps", delta = 0.2)
  expect_equal(res$delta_per_group, 0.05)
  res2 <- calibrate_by_group(losses, lambda, group, alpha = 0.1,
                             method = "rcps", delta = 0.2,
                             simultaneous = FALSE)
  expect_equal(res2$delta_per_group, 0.2)
})

test_that("group calibration accepts loss objects and named alpha", {
  set.seed(3)
  scores <- matrix(runif(400 * 4), 400, 4)
  y <- sample(1:4, 400, TRUE)
  colnames(scores) <- letters[1:4]
  lm <- loss_matrix_classification(scores, y[1:400], lambda = seq(0, 1, 0.1))
  group <- rep(c("a", "b"), each = 200)
  res <- calibrate_by_group(lm, group = group,
                            alpha = c(a = 0.1, b = 0.2), method = "crc")
  expect_equal(unname(res$alpha), c(0.1, 0.2))
  expect_error(calibrate_by_group(lm, group = group[-1], alpha = 0.1),
               "every calibration")
})
