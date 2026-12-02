test_that("OC-SAR recovers the simulated event study", {
  sim <- ocsar_simulate(side = 15, TT = 14, seed = 3)
  fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 19)
  expect_s3_class(fit, "ocsar")
  expect_lt(abs(unname(fit$theta["rho"]) - 0.35), 0.1)
  g <- sim$cohort; tr <- is.finite(g)
  truth <- sapply(0:4, function(k) mean(sim$Delta[cbind(which(tr), g[tr] + k)]))
  est <- fit$effects$est[fit$effects$estimand == "ATT" & fit$effects$k >= 0]
  expect_lt(max(abs(est - truth)), 0.5)
  lead <- fit$effects[fit$effects$estimand == "ATT" & fit$effects$k < 0, ]
  expect_true(all(abs(lead$est) < 0.5))
  expect_s3_class(ocsar_map(fit, 10), "data.frame")
  expect_true(is.finite(fit$loglik))
  expect_true(fit$placebo$p_value >= 0 && fit$placebo$p_value <= 1)
  expect_equal(nrow(fit$average), 3)
})

test_that("balanced window, trend variant and parametric tail run", {
  sim <- ocsar_simulate(side = 12, TT = 12, seed = 4)
  f1 <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 9, balance_e = 3)
  expect_true(all(f1$effects$k <= 6))
  f2 <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 9, trend = TRUE)
  expect_true(any(f2$labels$type == "extra"))
  f3 <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 9, pool_after = 2)
  f4 <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 9)
  lr <- ocsar_lr_test(f3, f4)
  expect_gt(lr$df, 0)
  expect_true(lr$p_value > 0.001)          # true impulse is constant: the restriction holds
})

test_that("sensitivity analysis detects and bounds a differential trend", {
  sim <- ocsar_simulate(side = 15, TT = 14, seed = 5, lambda = 0.1)
  fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 19,
               sensitivity = seq(-0.3, 0.3, by = 0.05))
  s <- ocsar_sensitivity(fit)
  expect_s3_class(s, "ocsar_sensitivity")
  expect_lt(abs(s$lambda_hat - 0.1), 0.06)
  g <- sim$cohort; tr <- is.finite(g)
  truth <- mean(sapply(0:4, function(k) mean(sim$Delta[cbind(which(tr), g[tr] + k)])))
  expect_true(s$robust_ci[1] <= truth && truth <= s$robust_ci[2])
})

test_that("weights from coordinates and model averaging", {
  sim <- ocsar_simulate(side = 10, TT = 10, cohorts = 5, n_seeds = 2, seed = 6)
  Wk <- ocsar_weights_coords(sim$coords, "knn", k = 8, longlat = FALSE)
  Wd <- ocsar_weights_coords(sim$coords, "decay", d = 2, h = 1, longlat = FALSE)
  expect_s3_class(Wd, "ocsar_weights")
  expect_equal(unname(Matrix::rowSums(Wd$W)), rep(1, 100))
  fits <- list(queen = ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -2:3, B = 5),
               knn8 = ocsar(sim$data, "id", "time", "y", "cohort", Wk, k = -2:3, B = 5),
               decay = ocsar(sim$data, "id", "time", "y", "cohort", Wd, k = -2:3, B = 5))
  sel <- ocsar_select_w(fits)
  expect_equal(sum(sel$weight), 1)
  av <- ocsar_average(fits)
  expect_true(all(c("ATT", "S1") %in% av$average$estimand))
})

test_that("inputs are validated", {
  sim <- ocsar_simulate(side = 8, TT = 10, cohorts = 5, n_seeds = 1, seed = 2)
  expect_error(ocsar(sim$data[-1, ], "id", "time", "y", "cohort", sim$weights, B = 3), "balanced")
  expect_error(ocsar(sim$data, "id", "time", "y", "cohort", list(), B = 3), "ocsar_weights")
  expect_error(ocsar_sensitivity(ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -2:2, B = 3)), "sensitivity")
})

test_that("convex combination of W is estimated by profile likelihood", {
  sim <- ocsar_simulate(side = 12, TT = 10, cohorts = 5, n_seeds = 3, seed = 8)
  Wk <- ocsar_weights_coords(sim$coords, "knn", k = 4, longlat = FALSE)
  Wm <- ocsar_weights_mix(list(sim$weights, Wk), c(.5, .5))
  expect_equal(unname(Matrix::rowSums(Wm$W)), rep(1, 144))
  expect_true(is.function(Wm$logdet))
  mx <- ocsar_mix_w(sim$data, "id", "time", "y", "cohort", list(queen = sim$weights, knn4 = Wk), step = 0.25, k = -2:3, B = 5)
  expect_s3_class(mx, "ocsar_mix")
  expect_equal(sum(mx$omega), 1)
  expect_gte(unname(mx$omega["queen"]), 0.5)        # the true W is queen
})
test_that("comparison with distant-control DiD agrees under the right model", {
  sim <- ocsar_simulate(side = 18, TT = 12, cohorts = c(5, 8), n_seeds = 2, seed = 9)
  fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 19)
  cmp <- ocsar_compare_did(fit, B = 49)
  expect_true(all(c("ocsar", "did_far", "p_value") %in% names(cmp)))
  expect_gt(cmp$p_value[cmp$estimand == "ATT" & cmp$k == "avg"], 0.01)
})

test_that("heterogeneous-rho test runs and returns a valid p-value", {
  sim <- ocsar_simulate(side = 10, TT = 10, cohorts = 5, n_seeds = 2, seed = 11)
  grp <- ifelse(sim$coords[, 1] <= 5, "w", "e")
  rt <- ocsar_rho_test(sim$data, "id", "time", "y", "cohort", sim$weights, groups = grp, k = -2:3)
  expect_s3_class(rt, "ocsar_rho_test")
  expect_equal(rt$df, 1)
  expect_true(rt$p_value >= 0 && rt$p_value <= 1)
  expect_length(rt$rho, 2)
})
test_that("surface and regions reproduce the equivalent 'controls' exactly", {
  sim <- ocsar_simulate(side = 10, TT = 10, cohorts = 5, n_seeds = 2, seed = 11)
  xy <- sim$coords; TT <- 10
  f_new <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 5, surface = 3, coords = xy)
  f_old <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 5,
                 controls = ocsar_surface_controls(xy, TT, degree = 3, times = sort(unique(sim$data$time))))
  expect_equal(f_new$average, f_old$average)
  expect_equal(f_new$loglik, f_old$loglik)
  reg <- ifelse(xy[, 1] <= 5, "w", "e")
  f_r <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 5, regions = reg)
  f_r2 <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 5,
                controls = ocsar_region_controls(reg, TT, times = sort(unique(sim$data$time))))
  expect_equal(f_r$average, f_r2$average)
  expect_equal(length(ocsar_surface_controls(xy, TT, 1)), 2 * (TT - 1))
  expect_equal(length(ocsar_surface_controls(xy, TT, 2)), 5 * (TT - 1))
  expect_error(ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, B = 0, surface = 2), "coords")
})

test_that("default k uses all available leads", {
  sim <- ocsar_simulate(side = 10, TT = 12, cohorts = c(6, 9), n_seeds = 2, seed = 12)
  f <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, B = 5)
  expect_equal(min(f$options$k), 2 - 9)
  expect_equal(max(f$options$k), min(6, 12 - 6))
  expect_equal(f$placebo$leads, length(seq(2 - 9, -2)))
})

test_that("the surface removes a smooth regional shock that the leads do not detect", {
  sim <- ocsar_simulate(side = 15, TT = 14, cohorts = c(6, 9), seed = 13)
  xy <- sim$coords; g <- sim$cohort; tr <- is.finite(g)
  # non-causal shock: ramp from period 6 on, centred where the treated are
  D2 <- as.matrix(stats::dist(xy))^2; bump <- as.vector(exp(-D2 / (2 * 2.5^2)) %*% tr); bump <- bump / max(bump)
  d <- sim$data; ii <- match(d$id, sort(unique(d$id))); d$y <- d$y - 0.4 * bump[ii] * pmax(d$time - 5, 0)
  truth <- mean(sapply(0:4, function(k) mean(sim$Delta[cbind(which(tr), g[tr] + k)])))
  f0 <- ocsar(d, "id", "time", "y", "cohort", sim$weights, k = -4:4, B = 9)
  f3 <- ocsar(d, "id", "time", "y", "cohort", sim$weights, k = -4:4, B = 9, surface = 3, coords = xy)
  b0 <- abs(f0$average$est[1] - truth); b3 <- abs(f3$average$est[1] - truth)
  expect_lt(b3, 0.7 * b0)
  expect_gt(f0$placebo$p_value, 0.05)      # the leads do not see the shock
})

test_that("ocsar_choose_w ranks candidates by likelihood", {
  sim <- ocsar_simulate(side = 10, TT = 10, cohorts = 5, n_seeds = 2, seed = 14)
  cand <- list(knn4 = ocsar_weights_coords(sim$coords, "knn", k = 4, longlat = FALSE),
               knn8 = ocsar_weights_coords(sim$coords, "knn", k = 8, longlat = FALSE),
               queen = sim$weights)
  s <- ocsar_choose_w(sim$data, "id", "time", "y", "cohort", cand, k = -3:3)
  expect_equal(nrow(s), 3); expect_equal(s$delta_AIC[1], 0)
  expect_equal(attr(s, "best"), s$W[1]); expect_equal(sum(s$weight), 1)
  expect_error(ocsar_choose_w(sim$data, "id", "time", "y", "cohort", cand, B = 9), "B = 0")
})
test_that("ocsar_map_draws reproduces se_map and E", {
  sim <- ocsar_simulate(side = 10, TT = 10, seed = 3)
  fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 19, seed = 2)
  expect_equal(dim(fit$theta_dev), c(length(fit$theta), 19))
  expect_equal(unname(rowMeans(fit$theta_dev)), rep(0, length(fit$theta)), tolerance = 1e-10)
  D <- ocsar_map_draws(fit, sim$weights)
  expect_equal(dim(D), c(length(fit$units), length(fit$times), 19))
  expect_equal(unname(apply(D, 1:2, sd)), unname(fit$se_map), tolerance = 1e-8)
  # with fun: summaries per replication, same values
  m <- ocsar_map_draws(fit, sim$weights, times = max(fit$times), fun = function(E) mean(E[, 1]))
  expect_equal(unlist(m), unname(colMeans(D[, length(fit$times), ])), tolerance = 1e-10)
  # pooled tail (pool_after) rebuilds the same impulse regressors
  fp <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 9, pool_after = 2, seed = 2)
  Dp <- ocsar_map_draws(fp, sim$weights)
  expect_equal(unname(apply(Dp, 1:2, sd)), unname(fp$se_map), tolerance = 1e-8)
  expect_error(ocsar_map_draws(fit, sim$weights, times = 999))
})