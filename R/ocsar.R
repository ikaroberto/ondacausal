#' Estimate a Causal Wave (OC-SAR) event study
#'
#' Fits \deqn{y_t = \rho W y_t + \tau y_{t-1} + \eta W y_{t-1} + \sum_{g,k}
#' (\delta_{g,k} D_{g,k,t} + \gamma_{g,k} W D_{g,k,t}) + \textrm{leads} + \mu_i + \alpha_t + \varepsilon_t}
#' by concentrated QML with two-way fixed effects, corrects the Nickell bias by
#' parametric bootstrap and returns the implied event study: the average effect
#' on treated units \eqn{k} periods after adoption (\code{ATT}), on untreated
#' first-order neighbours (\code{S1}) and second-order neighbours (\code{S2}),
#' plus placebo leads (\eqn{k < 0}) whose nullity is the testable implication
#' of spatially filtered parallel trends (SFPT).
#'
#' @param data Long data frame with one row per unit and period (balanced panel).
#' @param id,time,y Column names of the unit identifier, period (numeric) and outcome.
#' @param cohort Column with the first treated period of each unit
#'   (\code{NA}, \code{0} or \code{Inf} for never treated). Must be constant within unit.
#' @param weights An \code{ocsar_weights} object whose rows follow \code{units}.
#' @param units Vector of unit identifiers in the order of the rows of
#'   \code{weights}. Defaults to \code{sort(unique(data[[id]]))}.
#' @param k Event times reported. Negative values are placebo leads; leads
#'   \eqn{k \le -2} enter the model (\eqn{k = -1} is the reference). \code{NULL} (default since 0.3.0)
#'   uses every available pre-treatment period as a lead (down to \code{k = -10}) and up to six
#'   post-treatment periods. Long leads make the placebo test cover the whole pre-period; with
#'   short leads, pre-trends older than the window are absorbed by the fixed effects and can
#'   contaminate the post-treatment estimates. The pre-0.3.0 default was \code{k = -4:6}.
#' @param coords Optional two-column matrix of coordinates (longitude, latitude or x, y), one row per
#'   unit in the order of \code{units}. Needed by \code{surface}.
#' @param surface Degree (0 to 3) of a regional surface: a polynomial in the standardised coordinates,
#'   interacted with period dummies, enters as nuisance regressors. It absorbs smooth, non-causal
#'   regional shocks (for example a drought or a state policy hitting the region where the treated
#'   concentrate), which the placebo leads do not detect when they start with the treatment.
#'   \code{0} (default) reproduces the pre-0.3.0 model; \code{3} adds 9 terms per period.
#' @param regions Optional vector (one entry per unit, in the order of \code{units}) of regions (for
#'   example states); region-by-period dummies enter as nuisance regressors. The alternative to
#'   \code{surface} when regional shocks are abrupt at administrative borders.
#' @param B Bootstrap replications (bias correction, standard errors, placebo test).
#' @param cluster Optional vector (one entry per unit) of spatial clusters for
#'   the wild bootstrap; \code{NULL} resamples residuals i.i.d.
#' @param saturated If \code{TRUE}, impulses are cohort-specific
#'   (\eqn{\delta_{g,k}, \gamma_{g,k}}); if \code{FALSE} they are common to all cohorts.
#' @param balance_e Balanced event window: for \eqn{k \ge 0}, only cohorts
#'   observed at least \code{balance_e} periods after adoption are averaged, so
#'   the composition does not change along the event study. \code{NULL} uses all.
#' @param trend Trend-robust variant: adds a linear trend per cohort
#'   (\eqn{\omega_g t 1\{G_i = g\}}) as a nuisance regressor, identified from
#'   the pre-treatment periods. Removes bias from differential linear trends,
#'   at the cost of precision and of vulnerability to anticipation.
#' @param pool_after Parametric tail: impulses with \eqn{k \ge} \code{pool_after}
#'   are restricted to be equal (per cohort). The long-run path is then generated
#'   by the propagation \eqn{\tau, \eta, \rho}, which stabilises the end of the
#'   event window. Test the restriction with \code{\link{ocsar_lr_test}}.
#' @param sensitivity Optional numeric grid of \eqn{\lambda}: hypothesised
#'   differential linear trends of the treated in the structural equation
#'   (\eqn{\lambda t 1\{\textrm{treated}\}}). See \code{\link{ocsar_sensitivity}}.
#' @param trend_test Also test for a differential linear trend of the treated with one degree of
#'   freedom: \eqn{\lambda} is the coefficient of \eqn{t 1\{\textrm{treated}\}} in an augmented fit, with
#'   bias correction and standard error from the same bootstrap. Against linear pre-trends it has more
#'   power than the joint test of the leads. Costs one extra fit per bootstrap replication.
#' @param controls Optional named list of N x T matrices (rows in the order of \code{units}, columns in
#'   the order of the sorted periods) entering the structural equation as nuisance regressors, for example
#'   group-by-period dummies or a source break interacted with treatment.
#' @param cores Number of parallel workers for the bootstrap (PSOCK cluster; results are reproducible
#'   for a given \code{seed} and \code{cores}).
#' @param df_correct Rescale bootstrap residuals by the degrees of freedom of the
#'   within transformation (recommended; keeps the placebo test at its nominal size).
#' @param rho_groups Optional vector (one entry per unit, in the order of \code{units}) of groups with
#'   their own spatial autoregressive parameter. Only the likelihood is computed (no bootstrap); used by
#'   \code{\link{ocsar_rho_test}}.
#' @param seed Random seed.
#' @param verbose Print progress messages.
#' @return An object of class \code{ocsar} with elements \code{effects} (data
#'   frame: estimand, k, est, se, lo, hi), \code{average} (mean over the
#'   reported \eqn{k \ge 0}), \code{placebo} (Hotelling test of the leads),
#'   \code{theta} (bias-corrected \eqn{\rho, \tau, \eta} and impulses),
#'   \code{se_theta}, \code{loglik}, \code{E} (N x T map of causal effects),
#'   \code{se_map}, \code{residuals} (N x (T-1) structural residuals after the
#'   two-way within transformation, used by the bootstrap), \code{theta_dev} (p x B matrix of
#'   centred bootstrap replications of \eqn{\theta}; \code{theta + theta_dev[, b]} is replication
#'   \code{b}, from which \code{\link{ocsar_map_draws}} rebuilds the effect map of each replication),
#'   \code{units},
#'   \code{times}, \code{cohort}, \code{ring1}, \code{ring2}.
#' @examples
#' sim <- ocsar_simulate(side = 12, TT = 12, seed = 1)
#' fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:4, B = 9)
#' fit
#' @export
ocsar <- function(data, id, time, y, cohort, weights, units = NULL, k = NULL, B = 99,
                  cluster = NULL, saturated = TRUE, balance_e = NULL, trend = FALSE,
                  pool_after = NULL, sensitivity = NULL, controls = NULL, trend_test = !trend, cores = 1, df_correct = TRUE, seed = 1, verbose = FALSE,
                  rho_groups = NULL, coords = NULL, surface = 0, regions = NULL) {
  if (!inherits(weights, "ocsar_weights")) stop("'weights' must come from ocsar_weights()")
  if (is.null(units)) units <- sort(unique(data[[id]]))
  times <- sort(unique(data[[time]])); N <- length(units); TT <- length(times)
  if (nrow(weights$W) != N) stop("weights and units have different sizes")
  i <- match(data[[id]], units); j <- match(data[[time]], times)
  if (anyNA(i)) stop("data contains units not listed in 'units'")
  Y <- matrix(NA_real_, N, TT); Y[cbind(i, j)] <- data[[y]]
  if (anyNA(Y)) stop("the panel must be balanced and without missing outcomes")
  gc <- as.vector(tapply(data[[cohort]], data[[id]], function(v) v[1])[as.character(units)])
  gc[is.na(gc) | gc == 0] <- Inf
  g <- ifelse(is.finite(gc), match(gc, times), Inf)
  if (any(is.finite(gc) & is.na(g))) stop("cohort values must be periods present in the data")
  if (any(g <= 2, na.rm = TRUE)) stop("cohorts must start at least two periods after the first period")
  if (!is.null(pool_after) && (pool_after < 1 || pool_after != round(pool_after))) stop("pool_after must be a positive integer")
  tr <- is.finite(g)
  if (!any(tr)) stop("no treated units")
  if (is.null(k)) k <- max(2 - max(g[tr]), -10):min(6, TT - min(g[tr]))
  nb <- lapply(seq_len(N), function(u) which(weights$A[u, ] != 0))
  nbmin <- function(v) vapply(seq_len(N), function(u) { x <- v[nb[[u]]]; if (length(x)) min(x) else Inf }, 0)
  e1 <- nbmin(g); ring1 <- !tr & is.finite(e1)
  e2 <- nbmin(ifelse(ring1, e1, Inf)); ring2 <- !tr & !ring1 & is.finite(e2)
  lim_k <- function(kk) if (!is.null(balance_e) && kk >= 0) TT - balance_e else TT
  evm <- function(M, sel, e, kk) {
    u <- which(sel & e + kk >= 1 & e + kk <= TT & e <= lim_k(kk))
    if (!length(u)) NA_real_ else mean(M[cbind(u, e[u] + kk)])
  }
  kpost <- k[k >= 0]
  summ <- function(Ep, Eq) {
    v <- c()
    for (kk in k) {
      M <- if (kk < 0) Eq else Ep
      v[paste0("ATT_", kk)] <- evm(M, tr, g, kk); v[paste0("S1_", kk)] <- evm(M, ring1, e1, kk)
      v[paste0("S2_", kk)] <- evm(M, ring2, e2, kk)
    }
    for (s in c("ATT", "S1", "S2")) v[paste0(s, "_avg")] <- mean(v[paste0(s, "_", kpost)], na.rm = TRUE)
    v
  }
  extra <- list()
  if (length(controls)) {
    if (is.null(names(controls)) || any(!nzchar(names(controls)))) stop("controls must be a named list")
    if (any(vapply(controls, function(M) !identical(dim(M), c(N, TT)), TRUE))) stop("each control must be an N x T matrix")
    extra <- controls
  }
  if (!surface %in% 0:3) stop("surface must be 0, 1, 2 or 3")
  if (surface > 0) {
    if (is.null(coords)) stop("surface > 0 needs coords")
    extra <- c(extra, ocsar_surface_controls(coords, TT, degree = surface, times = times))
  }
  if (!is.null(regions)) {
    if (length(regions) != N) stop("regions must have one entry per unit")
    extra <- c(extra, ocsar_region_controls(regions, TT, times = times))
  }
  if (length(extra) && any(duplicated(names(extra)))) stop("duplicated control names (rename the entries of 'controls')")
  if (trend) for (c in sort(unique(g[tr]))) extra[[paste0("trend_", times[c])]] <- outer(1 * (g == c), seq_len(TT))
  sens_H <- if (length(sensitivity)) lapply(sensitivity, function(l) l * outer(1 * tr, seq_len(TT))) else NULL
  kpre <- k[k <= -2]
  m <- ocsar_engine(Y, weights, g, summ, extra = extra, kpre = if (length(kpre)) kpre else -2, B = B,
                    cluster = cluster, seed = seed, verbose = verbose, saturated = saturated,
                    df_correct = df_correct, pool_after = pool_after, sens_H = sens_H, cores = cores,
                    trend_test = (trend_test || length(sensitivity) > 0) && !trend, rho_groups = rho_groups)
  if (!is.null(rho_groups)) return(structure(m, class = "ocsar_ll"))
  if (B == 0) return(structure(m, class = "ocsar_ll"))
  tab <- function(point, se) {
    nm <- names(point); avg <- grepl("_avg$", nm)
    sp <- do.call(rbind, strsplit(nm[!avg], "_"))
    eff <- data.frame(estimand = sp[, 1], k = as.integer(sp[, 2]), est = unname(point[!avg]), se = unname(se[!avg]))
    eff$lo <- eff$est - 1.96 * eff$se; eff$hi <- eff$est + 1.96 * eff$se
    eff <- eff[!is.na(eff$est), ]; rownames(eff) <- NULL
    av <- data.frame(estimand = sub("_avg$", "", nm[avg]), est = unname(point[avg]), se = unname(se[avg]))
    av$lo <- av$est - 1.96 * av$se; av$hi <- av$est + 1.96 * av$se
    list(eff = eff, avg = av[!is.na(av$est), ])
  }
  t0 <- tab(m$point, m$se)
  placebo <- data.frame(leads = m$n_leads, wald = m$wald, p_value = m$p_wald, lambda = m$lambda_hat,
                        lambda_se = m$lambda_se, p_lambda = 2 * stats::pnorm(-abs(m$lambda_hat / m$lambda_se)))
  sens <- NULL
  if (length(sensitivity)) {
    sens <- do.call(rbind, lapply(seq_along(sensitivity), function(s) {
      a <- tab(m$sensitivity[[s]]$point, m$sensitivity[[s]]$se)$avg; cbind(lambda = sensitivity[s], a)
    }))
    sens <- list(grid = sens, lambda_hat = m$lambda_hat, lambda_se = m$lambda_se)
  }
  structure(c(m[c("theta_raw", "theta", "se_theta", "labels", "point", "se", "draws", "E", "Epre", "se_map",
                  "loglik", "npar", "Vl", "B", "residuals", "theta_dev")],
              list(effects = t0$eff, average = t0$avg, placebo = placebo, sensitivity = sens,
                   units = units, times = times, cohort = gc, ring1 = ring1, ring2 = ring2, entry = g, entry1 = e1, Y = Y,
                   options = list(trend = trend, pool_after = pool_after, balance_e = balance_e, k = k,
                                  surface = surface, regions = !is.null(regions)),
                   call = match.call())), class = "ocsar")
}

#' @export
print.ocsar <- function(x, ...) {
  cat("Causal Wave (OC-SAR) event study\n")
  cat(sprintf("Units: %d | periods: %d | treated: %d | ring-1 neighbours: %d | log-lik: %.1f\n",
              length(x$units), length(x$times), sum(is.finite(x$cohort)), sum(x$ring1), x$loglik))
  p <- rbind(estimate = x$theta[1:3], se = x$se_theta[1:3])
  cat("\nBias-corrected propagation parameters:\n"); print(round(p, 3))
  cat("\nEvent study (ATT = treated; S1/S2 = untreated neighbours of order 1/2):\n")
  e <- x$effects; e[, 3:6] <- round(e[, 3:6], 3); print(e, row.names = FALSE)
  cat("\nAverage over k >= 0:\n"); a <- x$average; a[, 2:5] <- round(a[, 2:5], 3); print(a, row.names = FALSE)
  cat(sprintf("\nPlacebo (joint test of %d leads, Hotelling T2): Wald = %.2f, p = %.3f\n",
              x$placebo$leads, x$placebo$wald, x$placebo$p_value))
  if (isTRUE(is.finite(x$placebo$lambda))) cat(sprintf("Differential linear trend of the treated (1 df): lambda = %.4f (se %.4f), p = %.3f\n",
              x$placebo$lambda, x$placebo$lambda_se, x$placebo$p_lambda))
  invisible(x)
}

#' @export
summary.ocsar <- function(object, ...) {
  list(parameters = rbind(estimate = object$theta[1:3], se = object$se_theta[1:3]),
       effects = object$effects, average = object$average, placebo = object$placebo,
       loglik = object$loglik)
}

#' Event-study plot of an OC-SAR fit
#'
#' @param x An \code{ocsar} object.
#' @param estimands Which estimands to draw.
#' @param ... Unused.
#' @return A \code{ggplot} object.
#' @export
plot.ocsar <- function(x, estimands = c("ATT", "S1"), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("install ggplot2 to plot")
  e <- x$effects[x$effects$estimand %in% estimands, ]
  ggplot2::ggplot(e, ggplot2::aes(.data$k, .data$est, ymin = .data$lo, ymax = .data$hi, colour = .data$estimand)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_vline(xintercept = -0.5, linetype = 2, colour = "grey60") +
    ggplot2::geom_pointrange(position = ggplot2::position_dodge(width = .35), size = .3) +
    ggplot2::labs(x = "Event time (k)", y = "Effect", colour = NULL) + ggplot2::theme_minimal()
}

#' Causal effect map for one period
#'
#' @param object An \code{ocsar} object.
#' @param time A period present in the data.
#' @return Data frame with unit, effect, standard error, z statistic and group
#'   (treated, ring 1, ring 2, other).
#' @export
ocsar_map <- function(object, time) {
  j <- match(time, object$times); if (is.na(j)) stop("time not found")
  grp <- ifelse(is.finite(object$cohort) & object$cohort <= time, "treated",
                ifelse(object$ring1, "ring 1", ifelse(object$ring2, "ring 2", "other")))
  data.frame(unit = object$units, effect = object$E[, j], se = object$se_map[, j],
             z = object$E[, j] / object$se_map[, j], group = grp)
}
