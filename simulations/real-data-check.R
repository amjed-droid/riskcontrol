# End-to-end check on real data (run from package root after install).
suppressMessages({library(riskcontrol); library(MASS)})
set.seed(42)
cat("== 1) Pima diabetes: FNR control among diabetics, alpha=0.1 ==\n")
d <- rbind(Pima.tr, Pima.te); d$type <- factor(d$type)
idx <- sample(nrow(d)); tr <- d[idx[1:266], ]; ca <- d[idx[267:399], ]; te <- d[idx[400:532], ]
fit <- glm(type ~ ., data = tr, family = binomial)
ca_pos <- ca[ca$type == "Yes", ]; te_pos <- te[te$type == "Yes", ]
s_ca <- predict(fit, ca_pos, type = "response")
s_te <- predict(fit, te_pos, type = "response")
lm <- loss_matrix_binary(s_ca, rep(1, nrow(ca_pos)),
                         lambda = seq(0, 1, by = 0.02), loss = "fnr")
for (m in c("crc", "rcps", "ltt")) {
  r <- switch(m, crc = crc_calibrate(lm, alpha = 0.1),
              rcps = rcps_calibrate(lm, alpha = 0.1, delta = 0.1),
              ltt = ltt_calibrate(lm, alpha = 0.1, delta = 0.1,
                                  method = "fixed_sequence"))
  fnr <- mean(!binary_decisions(s_te, r))
  cat(sprintf("%-5s lambda=%.2f test FNR=%.3f (n_test_pos=%d)\n",
              toupper(m), r$lambda_hat, fnr, length(s_te)))
}
cat("\n== 2) Boston housing: interval miscoverage, alpha=0.1 ==\n")
idx <- sample(nrow(Boston)); tr <- Boston[idx[1:253], ]
ca <- Boston[idx[254:380], ]; te <- Boston[idx[381:506], ]
fit <- lm(medv ~ ., data = tr)
lm2 <- loss_matrix_regression(ca$medv, lambda = seq(0, 20, by = 0.5),
                             pred = predict(fit, ca))
r <- rcps_calibrate(lm2, alpha = 0.1, delta = 0.1)
iv <- prediction_intervals(pred = predict(fit, te), lambda = r)
cat(sprintf("RCPS lambda=%.1f test miscoverage=%.3f mean width=%.1f\n",
            r$lambda_hat, mean(te$medv < iv$lower | te$medv > iv$upper),
            mean(iv$upper - iv$lower)))
cat("\n== 3) Fiji quakes (spatial): localized interval control ==\n")
# Predict magnitude from depth/stations; calibrate locally near a
# target location with spconform kernel weights vs globally.
q <- quakes[sample(nrow(quakes)), ]
tr <- q[1:500, ]; ca <- q[501:800, ]; te <- q[801:1000, ]
fit <- lm(mag ~ depth + stations, data = tr)
lam <- seq(0, 1.5, by = 0.05)
lm3 <- loss_matrix_regression(ca$mag, lambda = lam,
                             pred = predict(fit, ca))
target <- c(median(te$lat), median(te$long))
w <- spatial_weights(cbind(ca$lat, ca$long), target, bandwidth = 2)
g <- crc_calibrate(lm3, alpha = 0.1)
lo <- crc_calibrate_weighted(lm3, weights = w, alpha = 0.1)
near <- sqrt((te$lat - target[1])^2 + (te$long - target[2])^2) < 2
misc <- function(l) mean(abs(te$mag[near] - predict(fit, te[near, ])) > l)
cat(sprintf("global lambda=%.2f local miscoverage=%.3f | weighted lambda=%.2f local miscoverage=%.3f (ESS=%.0f, n_near=%d)\n",
            g$lambda_hat, misc(g$lambda_hat), lo$lambda_hat,
            misc(lo$lambda_hat), lo$ess, sum(near)))
cat("\n== 4) Diagnostics on the Pima losses ==\n")
print(diagnose_calibration(lm, alpha = 0.1))
