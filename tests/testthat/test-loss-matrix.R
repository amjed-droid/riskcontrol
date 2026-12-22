test_that("classification loss is miscoverage of the threshold set", {
  scores <- rbind(c(0.8, 0.2), c(0.3, 0.7), c(0.6, 0.4))
  colnames(scores) <- c("a", "b")
  # True scores 0.8, 0.7, 0.4; covered once 1 - lambda <= true score.
  lm <- loss_matrix_classification(scores, c("a", "b", "b"),
                                   lambda = c(0, 0.25, 0.65))
  expect_equal(unname(lm$losses),
               rbind(c(1, 0, 0), c(1, 1, 0), c(1, 1, 0)))
  expect_true(lm$monotone)
  lm2 <- loss_matrix_classification(scores, c(1, 2, 2),
                                    lambda = c(0, 0.25, 0.65))
  expect_equal(lm$losses, lm2$losses)
  expect_error(loss_matrix_classification(scores, c("a", "b", "c")),
               "do not match")
  expect_error(loss_matrix_classification(scores, c(1, 2, 3)),
               "integer class indices")
})

test_that("multilabel FNR and FDR losses are per-observation rates", {
  scores <- rbind(c(0.9, 0.4, 0.1), c(0.2, 0.2, 0.2))
  y <- rbind(c(1, 1, 0), c(0, 0, 0))
  # lambda = 0.5: set = {1}; FNR = 1/2 for row 1, 0 for row 2 (no true
  # labels); FDR = 0 and 0 (empty set in row 2).
  # lambda = 1: set = all; FNR = 0, 0; FDR = 1/3, 1.
  fnr <- loss_matrix_multilabel(scores, y, lambda = c(0.5, 1),
                                loss = "fnr")
  expect_equal(unname(fnr$losses), rbind(c(0.5, 0), c(0, 0)))
  expect_true(fnr$monotone)
  fdr <- loss_matrix_multilabel(scores, y, lambda = c(0.5, 1),
                                loss = "fdr")
  expect_equal(unname(fdr$losses), rbind(c(0, 1 / 3), c(0, 1)))
  expect_false(fdr$monotone)
  expect_error(loss_matrix_multilabel(scores, y[, 1:2]), "same dimensions")
})

test_that("binary FNR/FPR losses follow the threshold rule", {
  scores <- c(0.9, 0.4, 0.8)
  y <- c(1, 1, 0)
  # lambda = 0.5: predict positive for scores >= 0.5: obs 1, 3.
  # FNR loss: obs 2 missed. FPR loss: obs 3 false alarm.
  fnr <- loss_matrix_binary(scores, y, lambda = 0.5, loss = "fnr")
  expect_equal(unname(fnr$losses[, 1]), c(0, 1, 0))
  fpr <- loss_matrix_binary(scores, y, lambda = 0.5, loss = "fpr")
  expect_equal(unname(fpr$losses[, 1]), c(0, 0, 1))
  expect_error(loss_matrix_binary(scores, c(1, 2, 0)), "binary")
})

test_that("regression loss is interval miscoverage", {
  y <- c(0, 2, -3)
  pred <- c(0, 0, 0)
  # Distances 0, 2, 3: covered once lambda reaches the distance.
  lm <- loss_matrix_regression(y, lambda = c(0, 2, 2.5), pred = pred)
  expect_equal(unname(lm$losses),
               rbind(c(0, 0, 0), c(1, 0, 0), c(1, 1, 1)))
  # Base intervals expanded by lambda.
  lm2 <- loss_matrix_regression(y, lambda = c(0, 1),
                                lower = c(-1, -1, -1),
                                upper = c(1, 1, 1))
  expect_equal(unname(lm2$losses),
               rbind(c(0, 0), c(1, 0), c(1, 1)))
  expect_error(loss_matrix_regression(y, lambda = 1), "Supply either")
  expect_error(loss_matrix_regression(y, lambda = -1, pred = pred),
               "non-negative")
})

test_that("helpers feed the calibration functions end to end", {
  set.seed(1)
  scores <- matrix(runif(400), nrow = 100, ncol = 4)
  y <- matrix(rbinom(400, 1, 0.3), nrow = 100, ncol = 4)
  lm <- loss_matrix_multilabel(scores, y)
  fit <- rcps_calibrate(lm$losses, lm$lambda, alpha = 0.2, delta = 0.1)
  expect_s3_class(fit, "riskcontrol_rcps")
  # FDR loss with LTT (Bonferroni), since it is not monotone.
  lm_fdr <- loss_matrix_multilabel(scores, y, loss = "fdr")
  fit_fdr <- ltt_calibrate(lm_fdr$losses, lm_fdr$lambda, alpha = 0.5,
                           delta = 0.1, method = "bonferroni")
  expect_s3_class(fit_fdr, "riskcontrol_ltt")
})
