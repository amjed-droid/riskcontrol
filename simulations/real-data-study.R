#!/usr/bin/env Rscript
# Systematic real-data study for riskcontrol.
#
# Design: repeated random splits of four real datasets into training,
# calibration and test parts. A fixed, simple model is trained on the
# training part; CRC, RCPS (WSR and Hoeffding bounds) and LTT
# (fixed-sequence) calibrate lambda on the calibration part at several
# calibration sizes and target levels alpha (delta = 0.1); the realised
# risk and efficiency (set size / interval width) are measured on the
# test part. Because the test part is finite, the "violation rate"
# (test risk > alpha) is a noisy estimate of the guarantee-failure
# probability and is reported with that caveat.
#
# Datasets (all shipped with R / MASS, so the study is reproducible
# offline):
#   * Pima Indians diabetes (MASS::Pima.tr + Pima.te, n = 532):
#     binary classification, false negative rate among positives.
#   * Forensic glass (MASS::fgl, n = 214): multi-class prediction
#     sets, miscoverage rate.
#   * Boston housing (MASS::Boston, n = 506): regression intervals,
#     miscoverage rate.
#   * AIDS2 (MASS::Aids2, n = 2843): binary classification (death),
#     false negative rate among positives.
#
# Usage: Rscript simulations/real-data-study.R [reps]
# Writes simulations/results-real-data.csv and prints a summary.

suppressPackageStartupMessages({
  library(riskcontrol)
  library(MASS)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 500L
set.seed(20261223)
delta <- 0.1
alphas <- c(0.1, 0.2)
n_cals <- c(50L, 100L, 200L)

# ---- task definitions -------------------------------------------------
# Each task returns, for one random split, calibration and test loss
# matrices plus an efficiency measure per lambda on the test part.

split_idx <- function(n, n_train, n_cal) {
  idx <- sample.int(n)
  list(train = idx[seq_len(n_train)],
       cal = idx[n_train + seq_len(n_cal)],
       test = idx[(n_train + n_cal + 1L):n])
}

task_pima <- function(n_cal) {
  d <- rbind(Pima.tr, Pima.te)
  d$y <- as.integer(d$type == "Yes")
  sp <- split_idx(nrow(d), 200L, n_cal)
  fit <- glm(y ~ npreg + glu + bp + skin + bmi + ped + age,
             data = d[sp$train, ], family = binomial())
  score <- function(i) as.numeric(predict(fit, d[i, ], type = "response"))
  cal_pos <- sp$cal[d$y[sp$cal] == 1]
  test_pos <- sp$test[d$y[sp$test] == 1]
  if (length(cal_pos) < 10 || length(test_pos) < 10) return(NULL)
  lambda <- seq(0, 1, by = 0.02)
  list(
    cal = loss_matrix_binary(score(cal_pos), d$y[cal_pos], lambda, "fnr"),
    test_losses = loss_matrix_binary(score(test_pos), d$y[test_pos],
                                     lambda, "fnr")$losses,
    efficiency = colMeans(outer(score(sp$test), lambda,
                                function(s, l) s >= 1 - l)),
    efficiency_name = "flag_rate"
  )
}

task_aids <- function(n_cal) {
  d <- Aids2
  d$y <- as.integer(d$status == "D")
  d$age <- as.numeric(d$age)
  sp <- split_idx(nrow(d), 1000L, n_cal)
  fit <- glm(y ~ state + sex + diag + age, data = d[sp$train, ],
             family = binomial())
  score <- function(i) as.numeric(predict(fit, d[i, ], type = "response"))
  cal_pos <- sp$cal[d$y[sp$cal] == 1]
  test_pos <- sp$test[d$y[sp$test] == 1]
  lambda <- seq(0, 1, by = 0.02)
  list(
    cal = loss_matrix_binary(score(cal_pos), d$y[cal_pos], lambda, "fnr"),
    test_losses = loss_matrix_binary(score(test_pos), d$y[test_pos],
                                     lambda, "fnr")$losses,
    efficiency = colMeans(outer(score(sp$test), lambda,
                                function(s, l) s >= 1 - l)),
    efficiency_name = "flag_rate"
  )
}

task_glass <- function(n_cal) {
  d <- fgl
  sp <- split_idx(nrow(d), 80L, n_cal)
  if (length(unique(d$type[sp$train])) < 6) return(NULL)
  fit <- lda(type ~ ., data = d[sp$train, ])
  probs <- function(i) predict(fit, d[i, ])$posterior
  lambda <- seq(0, 1, by = 0.02)
  list(
    cal = loss_matrix_classification(probs(sp$cal), d$type[sp$cal], lambda),
    test_losses = loss_matrix_classification(probs(sp$test),
                                             d$type[sp$test],
                                             lambda)$losses,
    efficiency = sapply(lambda, function(l)
      mean(rowSums(probs(sp$test) >= 1 - l))),
    efficiency_name = "set_size"
  )
}

task_boston <- function(n_cal) {
  d <- Boston
  sp <- split_idx(nrow(d), 200L, n_cal)
  fit <- lm(medv ~ ., data = d[sp$train, ])
  pred <- function(i) as.numeric(predict(fit, d[i, ]))
  lambda <- seq(0, 15, by = 0.25)
  list(
    cal = loss_matrix_regression(d$medv[sp$cal], lambda,
                                 pred = pred(sp$cal)),
    test_losses = loss_matrix_regression(d$medv[sp$test], lambda,
                                         pred = pred(sp$test))$losses,
    efficiency = 2 * lambda,
    efficiency_name = "interval_width"
  )
}

tasks <- list(pima_fnr = task_pima, aids_fnr = task_aids,
              glass_miscoverage = task_glass,
              boston_miscoverage = task_boston)

# ---- one repetition ---------------------------------------------------
run_rep <- function(rep_id) {
  rows <- list()
  for (task_name in names(tasks)) {
    # Glass has only 214 rows, so its calibration sizes are smaller.
    task_n_cals <- if (task_name == "glass_miscoverage") c(30L, 50L, 80L)
                   else n_cals
    for (n_cal in task_n_cals) {
      dat <- tryCatch(tasks[[task_name]](n_cal),
                      error = function(e) NULL)
      if (is.null(dat)) next
      lm <- dat$cal
      test_risk <- colMeans(dat$test_losses)
      for (alpha in alphas) {
        fits <- list(
          CRC = crc_calibrate(lm$losses, lm$lambda, alpha),
          `RCPS-WSR` = rcps_calibrate(lm$losses, lm$lambda, alpha,
                                      delta, bound = "wsr"),
          `RCPS-Hoeffding` = rcps_calibrate(lm$losses, lm$lambda, alpha,
                                            delta, bound = "hoeffding"),
          `LTT-FS` = ltt_calibrate(lm$losses, lm$lambda, alpha, delta,
                                   method = "fixed_sequence")
        )
        for (method in names(fits)) {
          f <- fits[[method]]
          rows[[length(rows) + 1L]] <- data.frame(
            rep = rep_id, task = task_name, n_cal = n_cal,
            alpha = alpha, method = method,
            feasible = f$feasible,
            lambda_hat = if (f$feasible) f$lambda_hat else NA_real_,
            test_risk = if (f$feasible) test_risk[f$index] else NA_real_,
            efficiency = if (f$feasible) dat$efficiency[f$index]
                         else NA_real_,
            efficiency_name = dat$efficiency_name,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  do.call(rbind, rows)
}

cat("Running", reps, "repetitions on", detectCores(), "cores...\n")
t0 <- Sys.time()
# Per-rep seeds for reproducibility under parallel execution.
seeds <- sample.int(.Machine$integer.max, reps)
results_list <- mclapply(seq_len(reps), function(r) {
  set.seed(seeds[r])
  run_rep(r)
}, mc.cores = min(4L, detectCores()))
results <- do.call(rbind, results_list)
cat("Elapsed:", round(as.numeric(difftime(Sys.time(), t0,
                                          units = "mins")), 2), "minutes\n")

out <- file.path("simulations", "results-real-data.csv")
write.csv(results, out, row.names = FALSE)
cat("Wrote", nrow(results), "rows to", out, "\n\n")

# ---- summary ----------------------------------------------------------
summary_table <- do.call(rbind, lapply(
  split(results, list(results$task, results$n_cal, results$alpha,
                      results$method), drop = TRUE),
  function(d) data.frame(
    task = d$task[1], n_cal = d$n_cal[1], alpha = d$alpha[1],
    method = d$method[1], reps = nrow(d),
    feasible_rate = mean(d$feasible),
    mean_lambda = mean(d$lambda_hat, na.rm = TRUE),
    mean_test_risk = mean(d$test_risk, na.rm = TRUE),
    violation_rate = mean(d$test_risk > d$alpha, na.rm = TRUE),
    mean_efficiency = mean(d$efficiency, na.rm = TRUE),
    efficiency_name = d$efficiency_name[1],
    stringsAsFactors = FALSE
  )))
summary_table <- summary_table[order(summary_table$task,
                                     summary_table$n_cal,
                                     summary_table$alpha,
                                     summary_table$method), ]
print(summary_table, row.names = FALSE, digits = 3)
write.csv(summary_table, sub("results-", "summary-", out),
          row.names = FALSE)
