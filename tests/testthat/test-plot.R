test_that("plot methods run for every result class", {
  set.seed(1)
  lambda <- seq(0.5, 1, by = 0.05)
  scores <- runif(500)
  losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
  losses2 <- outer(scores, lambda, function(s, l) as.numeric(s > l - 0.1))
  results <- list(
    crc_calibrate(losses, lambda, alpha = 0.1),
    rcps_calibrate(losses, lambda, alpha = 0.1),
    rcps_calibrate(losses, lambda, alpha = 0.001),  # abstains
    ltt_calibrate(losses, lambda, alpha = 0.1, method = "holm"),
    ltt_calibrate_multi(list(losses, losses2), lambda,
                        alpha = c(0.1, 0.2), method = "holm")
  )
  pdf(NULL)
  on.exit(dev.off())
  for (res in results) {
    expect_identical(plot(res), res)
  }
})
