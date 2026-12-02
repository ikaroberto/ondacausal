#' Sensitivity of the OC-SAR to violations of SFPT
#'
#' No pre-trend test detects arbitrarily small violations of parallel trends.
#' Following the logic of Rambachan and Roth (2023), this function reports how
#' the average effects change when a differential linear trend of the treated,
#' \eqn{\lambda t 1\{\textrm{treated}\}}, is allowed in the structural equation
#' (it propagates through the same spatial and temporal system). It gives
#' (i) the effect and confidence interval for each \eqn{\lambda} of the grid
#' passed to \code{ocsar(..., sensitivity = )}, (ii) the breakdown values, the
#' smallest positive and negative \eqn{\lambda} at which the interval contains
#' zero, (iii) a benchmark: the bias-corrected estimate of \eqn{\lambda} from
#' the pre-treatment periods and its bootstrap standard error, and (iv) a
#' robust interval, the union of the intervals over the \eqn{\lambda} that the
#' pre-treatment data do not reject (\eqn{\hat\lambda \pm z\,se}, scaled by \code{M}).
#'
#' Point estimates for each \eqn{\lambda} reuse the bootstrap bias correction and
#' deviations of the main fit (a first-order approximation, exact for the
#' impulses given \eqn{\rho}).
#'
#' @param fit An \code{ocsar} object estimated with \code{sensitivity = } a grid of \eqn{\lambda}.
#' @param estimand \code{"ATT"}, \code{"S1"} or \code{"S2"} (average over \eqn{k \ge 0}).
#' @param M Multiplier of the pre-treatment confidence set for \eqn{\lambda}
#'   (\code{M = 1}: the 95\% set; \code{M = 2}: violations twice as large).
#' @param level Confidence level.
#' @return A list with \code{grid}, \code{breakdown} (negative and positive),
#'   \code{lambda_hat}, \code{lambda_se}, \code{lambda_set} and \code{robust_ci}.
#' @examples
#' sim <- ocsar_simulate(side = 12, TT = 12, seed = 1)
#' fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 9,
#'              sensitivity = seq(-0.1, 0.1, by = 0.05))
#' ocsar_sensitivity(fit)
#' @export
ocsar_sensitivity <- function(fit, estimand = "ATT", M = 1, level = 0.95) {
  if (is.null(fit$sensitivity)) stop("estimate with ocsar(..., sensitivity = <grid of lambda>)")
  z <- qnorm(1 - (1 - level) / 2)
  g <- fit$sensitivity$grid; g <- g[g$estimand == estimand, ]; g <- g[order(g$lambda), ]
  g$lo <- g$est - z * g$se; g$hi <- g$est + z * g$se
  covers <- g$lo <= 0 & g$hi >= 0
  # breakdown: interpolate the first crossing on each side of lambda = 0
  bk <- function(side) {
    s <- if (side > 0) g[g$lambda >= 0, ] else g[g$lambda <= 0, ][rev(seq_len(sum(g$lambda <= 0))), ]
    if (!nrow(s)) return(NA)
    cv <- s$lo <= 0 & s$hi >= 0; if (cv[1]) return(s$lambda[1]); j <- which(cv)[1]
    if (is.na(j)) return(NA)
    f <- function(r) ifelse(s$est[r] > 0, s$lo[r], -s$hi[r])          # distance of the bound to zero
    s$lambda[j - 1] + (s$lambda[j] - s$lambda[j - 1]) * f(j - 1) / (f(j - 1) - f(j))
  }
  lh <- fit$sensitivity$lambda_hat; ls <- fit$sensitivity$lambda_se
  set <- if (is.na(lh)) c(NA, NA) else c(lh - M * z * ls, lh + M * z * ls)
  rob <- c(NA, NA)
  if (!is.na(set[1])) {
    if (set[1] < min(g$lambda) || set[2] > max(g$lambda)) warning("the grid of lambda does not cover the pre-treatment set; widen it")
    sel <- c(set[1], g$lambda[g$lambda > set[1] & g$lambda < set[2]], set[2])
    lo <- stats::approx(g$lambda, g$lo, sel, rule = 2)$y; hi <- stats::approx(g$lambda, g$hi, sel, rule = 2)$y
    rob <- c(min(lo), max(hi))
  }
  structure(list(estimand = estimand, grid = g[, c("lambda", "est", "se", "lo", "hi")],
                 breakdown = c(negative = bk(-1), positive = bk(1)), lambda_hat = lh, lambda_se = ls,
                 lambda_set = set, robust_ci = rob, M = M), class = "ocsar_sensitivity")
}

#' @export
print.ocsar_sensitivity <- function(x, ...) {
  cat(sprintf("Sensitivity of the average %s to a differential linear trend of the treated (lambda)\n", x$estimand))
  g <- x$grid; g[] <- lapply(g, round, 4); print(g, row.names = FALSE)
  cat(sprintf("\nBreakdown lambda (interval reaches zero): %s / %s\n",
              format(signif(x$breakdown[1], 3)), format(signif(x$breakdown[2], 3))))
  cat(sprintf("Pre-treatment estimate of lambda: %.4f (se %.4f); set x M=%g: [%.4f, %.4f]\n",
              x$lambda_hat, x$lambda_se, x$M, x$lambda_set[1], x$lambda_set[2]))
  cat(sprintf("Robust interval for the average %s: [%.4f, %.4f]\n", x$estimand, x$robust_ci[1], x$robust_ci[2]))
  invisible(x)
}

#' Compare and average OC-SAR fits across spatial weight matrices
#'
#' Fits with different \eqn{W} (same data and regressors) are compared by the
#' concentrated log-likelihood and AIC. \code{ocsar_average} combines them with
#' Akaike weights \eqn{w_m \propto \exp(-\textrm{AIC}_m/2)}, so the result does
#' not hinge on a single choice of \eqn{W}; its standard error adds the
#' between-model dispersion (\eqn{se^2 = \sum_m w_m [se_m^2 + (\hat\beta_m - \bar\beta)^2]}).
#' A family indexed by a parameter (for example the decay scale of
#' \code{ocsar_weights_coords(method = "decay")}) gives a profile-likelihood
#' estimate of that parameter.
#'
#' @param fits Named list of \code{ocsar} objects.
#' @return \code{ocsar_select_w}: data frame with loglik, AIC, Akaike weight and
#'   average effects of each fit. \code{ocsar_average}: list with the averaged
#'   \code{effects}, \code{average} and the \code{weights}.
#' @export
ocsar_select_w <- function(fits) {
  if (is.null(names(fits))) names(fits) <- paste0("W", seq_along(fits))
  ll <- vapply(fits, function(f) f$loglik, 0); np <- vapply(fits, function(f) f$npar, 0)
  aic <- -2 * ll + 2 * np; w <- exp(-(aic - min(aic)) / 2); w <- w / sum(w)
  av <- function(f, s) { a <- f$average; v <- a$est[a$estimand == s]; if (length(v)) v else NA }
  out <- data.frame(W = names(fits), loglik = ll, AIC = aic, weight = w,
                    ATT = vapply(fits, av, 0, s = "ATT"), S1 = vapply(fits, av, 0, s = "S1"),
                    S2 = vapply(fits, av, 0, s = "S2"), row.names = NULL)
  out[order(out$AIC), ]
}

#' @rdname ocsar_select_w
#' @export
ocsar_average <- function(fits) {
  sel <- ocsar_select_w(fits); w <- stats::setNames(sel$weight, sel$W)
  if (is.null(names(fits))) names(fits) <- paste0("W", seq_along(fits))
  comb <- function(get, key) {
    tabs <- lapply(names(fits), function(n) { d <- get(fits[[n]]); d$w <- w[n]; d })
    d <- do.call(rbind, tabs); kk <- interaction(d[, key], drop = TRUE)
    out <- do.call(rbind, lapply(split(d, kk), function(z) {
      z$w <- z$w / sum(z$w); m <- sum(z$w * z$est)
      cbind(z[1, key, drop = FALSE], est = m, se = sqrt(sum(z$w * (z$se^2 + (z$est - m)^2))))
    }))
    out$lo <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se; rownames(out) <- NULL; out
  }
  list(effects = comb(function(f) f$effects, c("estimand", "k")),
       average = comb(function(f) f$average, "estimand"), weights = sel[, c("W", "loglik", "AIC", "weight")])
}

#' Likelihood-ratio test of a restricted OC-SAR fit
#'
#' Compares nested fits on the same data and \eqn{W}, typically the parametric
#' tail (\code{pool_after}) against the free event study.
#'
#' @param restricted,unrestricted \code{ocsar} objects.
#' @return Data frame with the LR statistic, degrees of freedom and p-value.
#' @export
ocsar_lr_test <- function(restricted, unrestricted) {
  lr <- 2 * (unrestricted$loglik - restricted$loglik); df <- unrestricted$npar - restricted$npar
  if (df <= 0) stop("'unrestricted' must have more parameters than 'restricted'")
  data.frame(LR = lr, df = df, p_value = pchisq(max(lr, 0), df, lower.tail = FALSE))
}

#' Simulate a staggered spatial panel from the OC-SAR data-generating process
#'
#' @param side Grid side (N = side^2 units).
#' @param TT Number of periods.
#' @param cohorts Adoption periods of the treated clusters.
#' @param rho,tau,eta Propagation parameters.
#' @param delta,gamma Direct impulse and impulse to neighbours.
#' @param n_seeds Treated clusters per cohort (each seed treats a 3 x 3 block).
#' @param lambda Differential linear trend of the treated in the structural
#'   equation (a violation of SFPT; the true effect is unchanged).
#' @param seed Random seed.
#' @return List with \code{data} (long panel with true effect column \code{te}),
#'   \code{weights}, \code{coords}, the matrix of true effects \code{Delta} and \code{cohort}.
#' @export
ocsar_simulate <- function(side = 15, TT = 14, cohorts = c(6, 9), rho = .35, tau = .4, eta = .1,
                           delta = 1, gamma = .5, n_seeds = 2, lambda = 0, seed = 1) {
  set.seed(seed)
  A <- ocsar_grid_adjacency(side); Wl <- ocsar_weights(A); W <- Wl$W; N <- side^2
  xy <- expand.grid(x = seq_len(side), y = seq_len(side))
  g <- rep(Inf, N)
  for (c in cohorts) for (s in seq_len(n_seeds)) {
    cand <- which(xy$x > 1 & xy$x < side & xy$y > 1 & xy$y < side & !is.finite(g))
    ctr <- cand[sample.int(length(cand), 1)]
    blk <- which(abs(xy$x - xy$x[ctr]) <= 1 & abs(xy$y - xy$y[ctr]) <= 1 & !is.finite(g)); g[blk] <- c
  }
  D <- outer(g, seq_len(TT), function(g, t) 1 * (t >= g))
  mu <- rnorm(N); al <- rnorm(TT, sd = .5)
  S <- Diagonal(N) - rho * W; LU <- lu(S)
  Y0 <- Y1 <- matrix(0, N, TT); y0 <- y1 <- as.vector(solve(LU, mu))
  for (t in seq_len(TT)) {
    e <- rnorm(N); v <- lambda * t * is.finite(g)
    y0 <- as.vector(solve(LU, tau * y0 + eta * as.vector(W %*% y0) + mu + al[t] + v + e))
    y1 <- as.vector(solve(LU, tau * y1 + eta * as.vector(W %*% y1) + delta * D[, t] +
                                gamma * as.vector(W %*% D[, t]) + mu + al[t] + v + e))
    Y0[, t] <- y0; Y1[, t] <- y1
  }
  data <- data.frame(id = rep(seq_len(N), TT), time = rep(seq_len(TT), each = N),
                     y = as.vector(Y1), te = as.vector(Y1 - Y0),
                     cohort = rep(ifelse(is.finite(g), g, NA), TT))
  list(data = data, weights = Wl, coords = as.matrix(xy), Delta = Y1 - Y0, cohort = g)
}

#' Estimate the spatial weight matrix as a convex combination of candidates
#'
#' Instead of choosing one \eqn{W}, estimates \eqn{\omega} in \eqn{W(\omega) = \sum_m \omega_m W_m} by
#' profile quasi-likelihood over a grid on the simplex (Debarsy and LeSage, 2018, use the same
#' combination). The choice of \eqn{W} becomes a parameter, with a likelihood-ratio confidence set.
#' The event study is then estimated at \eqn{\hat\omega}; with \code{average = TRUE} it is averaged
#' over the points of the confidence set, with weights proportional to the likelihood, so the
#' uncertainty about \eqn{\omega} enters the standard errors.
#'
#' @inheritParams ocsar
#' @param weights Named list of \code{ocsar_weights} (the candidates).
#' @param step Grid step on the simplex.
#' @param average Average the event study over the confidence set of \eqn{\omega}.
#' @param max_fits Maximum number of grid points refitted with bootstrap when \code{average = TRUE}.
#' @param ... Further arguments to \code{\link{ocsar}} (k, B, cluster, ...).
#' @return A list with \code{profile} (grid, log-likelihood, in the 95\% set), \code{omega},
#'   \code{fit} (the \code{ocsar} fit at \eqn{\hat\omega}) and, if requested, \code{average}.
#' @export
ocsar_mix_w <- function(data, id, time, y, cohort, weights, step = 0.1, average = FALSE, max_fits = 5, ...) {
  M <- length(weights); if (M < 2) stop("give at least two candidate matrices")
  nm <- if (is.null(names(weights))) paste0("W", seq_len(M)) else names(weights)
  K <- round(1 / step); comb <- function(m, k) if (m == 1) matrix(k, 1) else do.call(rbind, lapply(0:k, function(i) cbind(i, comb(m - 1, k - i))))
  G <- comb(M, K) / K; colnames(G) <- nm
  args <- list(...); args$B <- NULL; args$trend_test <- NULL; args$sensitivity <- NULL
  ll <- apply(G, 1, function(o) {
    Wo <- ocsar_weights_mix(weights, o)
    do.call(ocsar, c(list(data = data, id = id, time = time, y = y, cohort = cohort, weights = Wo, B = 0, trend_test = FALSE), args))$loglik
  })
  prof <- data.frame(G, loglik = ll); prof$in_set <- 2 * (max(ll) - ll) <= stats::qchisq(.95, M - 1)
  best <- G[which.max(ll), ]
  fitb <- function(o) ocsar(data, id, time, y, cohort, weights = ocsar_weights_mix(weights, o), ...)
  fit <- fitb(best); out <- list(profile = prof, omega = best, fit = fit)
  if (average) {
    sel <- order(-ll)[seq_len(min(max_fits, sum(prof$in_set)))]
    fits <- c(list(fit), lapply(sel[-1], function(i) fitb(G[i, ])))
    names(fits) <- vapply(sel, function(i) paste(round(G[i, ], 2), collapse = "/"), "")
    out$average <- ocsar_average(fits)
  }
  structure(out, class = "ocsar_mix")
}

#' @export
print.ocsar_mix <- function(x, ...) {
  cat("Spatial weights estimated as a convex combination\n")
  cat("omega-hat:", paste(names(x$omega), round(x$omega, 2), sep = " = ", collapse = ", "), "\n")
  s <- x$profile[x$profile$in_set, ]
  cat("95% likelihood-ratio set:", nrow(s), "of", nrow(x$profile), "grid points; ranges:",
      paste(names(x$omega), apply(s[, names(x$omega), drop = FALSE], 2, function(v) paste0("[", min(v), ", ", max(v), "]")), collapse = " "), "\n\n")
  print(x$fit$average, row.names = FALSE)
  if (!is.null(x$average)) { cat("\nAveraged over the confidence set of omega:\n"); print(x$average$average, row.names = FALSE) }
  invisible(x)
}
#' Specification test: OC-SAR against a difference-in-differences with distant controls
#'
#' Far from the treated units (outside rings 1 and 2), spillovers are small, so a
#' difference-in-differences that uses only those units as controls (cohort by cohort, base period
#' \eqn{G_i - 1}, the logic of Callaway and Sant'Anna with rings) is approximately unbiased for the
#' effect on the treated and on ring 1 whether or not the OC-SAR structure is right. If the OC-SAR is
#' correctly specified the two estimates agree; a large difference signals misspecification
#' (wrong \eqn{W}, propagation or persistence). The test is approximate: under the OC-SAR the
#' distant controls still receive a small share of the spillover, which biases the comparison
#' estimator slightly towards zero.
#'
#' @param fit An \code{ocsar} object.
#' @param B Bootstrap replications (units resampled, or clusters if \code{cluster} is given).
#' @param cluster Optional cluster vector (one per unit, in the order of \code{fit$units}).
#' @param seed Random seed.
#' @return Data frame by estimand and event time (and the average over \eqn{k \ge 0}): OC-SAR,
#'   comparison DiD, difference, standard error of the difference (sum of variances, conservative)
#'   and p-value.
#' @export
ocsar_compare_did <- function(fit, B = 199, cluster = NULL, seed = 1) {
  set.seed(seed)
  Y <- fit$Y; g <- fit$entry; e1 <- fit$entry1; tr <- is.finite(g); r1 <- fit$ring1; far <- !tr & !r1 & !fit$ring2
  TT <- ncol(Y); ks <- sort(unique(fit$effects$k[fit$effects$k >= 0]))
  did <- function(u) {
    est <- function(sel, e) sapply(ks, function(k) {
      cs <- sort(unique(e[u][sel[u] & is.finite(e[u]) & e[u] + k <= TT & e[u] >= 2]))
      if (!length(cs)) return(NA)
      v <- sapply(cs, function(c) { a <- u[sel[u] & e[u] == c]; f <- u[far[u]]
        c(mean(Y[a, c + k] - Y[a, c - 1]) - mean(Y[f, c + k] - Y[f, c - 1]), length(a)) })
      sum(v[1, ] * v[2, ]) / sum(v[2, ]) })
    a <- est(tr, g); s <- est(r1, e1); c(a, mean(a, na.rm = TRUE), s, mean(s, na.rm = TRUE))
  }
  N <- nrow(Y); u0 <- seq_len(N); pt <- did(u0)
  grp <- if (is.null(cluster)) u0 else as.integer(factor(cluster)); ids <- split(u0, grp)
  bs <- replicate(B, did(unlist(ids[sample.int(length(ids), length(ids), replace = TRUE)], use.names = FALSE)))
  se <- apply(bs, 1, sd, na.rm = TRUE)
  lab <- data.frame(estimand = rep(c("ATT", "S1"), each = length(ks) + 1), k = rep(c(ks, NA), 2))
  oc <- function(e, k) { if (is.na(k)) { a <- fit$average; a[a$estimand == e, c("est", "se")] }
    else { z <- fit$effects; z[z$estimand == e & z$k == k, c("est", "se")] } }
  o <- do.call(rbind, Map(function(e, k) { r <- oc(e, k); if (!nrow(r)) data.frame(est = NA, se = NA) else r }, lab$estimand, lab$k))
  out <- data.frame(lab, ocsar = o$est, did_far = pt, diff = o$est - pt, se_diff = sqrt(o$se^2 + se^2))
  out$p_value <- 2 * pnorm(-abs(out$diff / out$se_diff)); out$k <- ifelse(is.na(out$k), "avg", as.character(out$k))
  rownames(out) <- NULL; out
}
#' Test for heterogeneous spatial propagation
#'
#' Likelihood-ratio test of a common spatial autoregressive parameter \eqn{\rho} against one
#' \eqn{\rho_r} per group of units (for example regions or clusters of centroids), keeping the
#' rest of the OC-SAR specification. A rejection means that the propagation differs across space,
#' and that the common-\eqn{\rho} effects (especially spillovers) average over different
#' propagation regimes; the model can then be estimated by group or with group-specific \eqn{W}.
#' The statistic is compared with a chi-square with (groups - 1) degrees of freedom; the Nickell
#' bias affects both fits alike and the test is approximate in short panels.
#'
#' @inheritParams ocsar
#' @param groups Vector with the group of each unit (in the order of \code{units}); at least two groups.
#' @param ... Further arguments passed to \code{\link{ocsar}} (for example \code{k}, \code{controls}).
#' @return A list of class \code{ocsar_rho_test} with the group-specific \eqn{\rho}, the common
#'   \eqn{\rho}, the LR statistic, degrees of freedom and p-value.
#' @examples
#' sim <- ocsar_simulate(side = 10, TT = 10, cohorts = 5, n_seeds = 2, seed = 1)
#' grp <- ifelse(sim$coords[, 1] <= 5, "west", "east")
#' ocsar_rho_test(sim$data, "id", "time", "y", "cohort", sim$weights, groups = grp, k = -2:3)
#' @export
ocsar_rho_test <- function(data, id, time, y, cohort, weights, groups, ...) {
  if (length(unique(groups)) < 2) stop("groups must have at least two levels")
  if (length(groups) != nrow(weights$W)) stop("groups must have one entry per unit")
  r <- ocsar(data, id, time, y, cohort, weights, B = 0, ...)
  u <- ocsar(data, id, time, y, cohort, weights, B = 0, rho_groups = groups, ...)
  lr <- max(0, 2 * (u$loglik - r$loglik)); df <- length(unique(groups)) - 1
  structure(list(rho = u$rho, rho_common = unname(r$theta_raw[1]), lr = lr, df = df,
                 p_value = pchisq(lr, df, lower.tail = FALSE)), class = "ocsar_rho_test")
}

#' @export
print.ocsar_rho_test <- function(x, ...) {
  cat("Heterogeneous propagation: one rho per group vs common rho\n")
  print(round(c(common = x$rho_common, x$rho), 3))
  cat(sprintf("LR = %.2f, df = %d, p = %.4f\n", x$lr, x$df, x$p_value)); invisible(x)
}