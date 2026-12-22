test_that("calibrators accept riskcontrol_losses objects directly", {
  set.seed(5)
  scores <- matrix(runif(300 * 6), 300, 6)
  y <- matrix(rbinom(300 * 6, 1, 0.3), 300, 6)
  lm_fnr <- loss_matrix_multilabel(scores, y, loss = "fnr")
  lm_fdr <- loss_matrix_multilabel(scores, y, loss = "fdr")

  direct <- crc_calibrate(lm_fnr, alpha = 0.1)
  manual <- crc_calibrate(lm_fnr$losses, lm_fnr$lambda, alpha = 0.1)
  expect_equal(direct$lambda_hat, manual$lambda_hat)

  expect_equal(rcps_calibrate(lm_fnr, alpha = 0.1)$lambda_hat,
               rcps_calibrate(lm_fnr$losses, lm_fnr$lambda,
                              alpha = 0.1)$lambda_hat)
  expect_equal(ltt_calibrate(lm_fdr, alpha = 0.2)$certified,
               ltt_calibrate(lm_fdr$losses, lm_fdr$lambda,
                             alpha = 0.2)$certified)
  multi <- ltt_calibrate_multi(list(fnr = lm_fnr, fdr = lm_fdr),
                               alpha = c(0.1, 0.2), method = "holm")
  expect_s3_class(multi, "riskcontrol_ltt_multi")
  d <- diagnose_calibration(lm_fnr, alpha = 0.1)
  expect_s3_class(d, "riskcontrol_diagnosis")
})

test_that("mismatched or missing lambda is an error", {
  lm <- loss_matrix_binary(runif(50), rbinom(50, 1, 0.5))
  expect_error(crc_calibrate(lm, lambda = c(0.1, 0.2), alpha = 0.1),
               "does not match")
  expect_error(crc_calibrate(lm$losses, alpha = 0.1), "required")
})
