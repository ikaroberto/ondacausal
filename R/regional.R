#' Regional controls for the OC-SAR: surface and region-by-period dummies
#'
#' \code{ocsar_surface_controls} builds a polynomial surface in the standardised coordinates,
#' interacted with period dummies (periods 2 to T; the first is the base): a flexible,
#' smooth regional shock \eqn{f_t(\textrm{lon}, \textrm{lat})}. \code{ocsar_region_controls}
#' builds region-by-period dummies (first region and first period omitted). Both return the named
#' list of N x T matrices that \code{\link{ocsar}} takes in \code{controls}; \code{ocsar(...,
#' surface = , regions = )} calls them internally.
#'
#' Why: a non-causal regional shock that starts with the treatment, where the treated concentrate,
#' biases the event study and is not detected by the placebo leads. In simulations on the geometry
#' of Brazilian municipalities, such a shock inflates the ATT by about one third with a lead-test
#' rejection rate of 3\%; the cubic surface removes most of the bias and costs almost nothing when
#' there is no regional shock.
#'
#' @param coords Two-column matrix of coordinates, one row per unit.
#' @param TT Number of periods.
#' @param degree Polynomial degree (1 to 3): 2, 5 or 9 terms per period.
#' @param times Optional labels of the periods (used in the names).
#' @param regions Vector with the region of each unit.
#' @return Named list of N x TT matrices.
#' @examples
#' xy <- cbind(runif(30), runif(30))
#' length(ocsar_surface_controls(xy, TT = 5, degree = 3))   # 9 terms x 4 periods
#' length(ocsar_region_controls(rep(c("a", "b", "c"), 10), TT = 5))   # 2 regions x 4 periods
#' @export
ocsar_surface_controls <- function(coords, TT, degree = 3, times = seq_len(TT)) {
  xy <- as.matrix(coords)
  if (ncol(xy) != 2 || anyNA(xy)) stop("coords must be a two-column matrix without NA")
  if (!degree %in% 1:3) stop("degree must be 1, 2 or 3")
  z <- scale(xy); x1 <- z[, 1]; x2 <- z[, 2]; N <- nrow(xy)
  S <- cbind(sx = x1, sy = x2)
  if (degree >= 2) S <- cbind(S, sx2 = x1^2, sy2 = x2^2, sxy = x1 * x2)
  if (degree >= 3) S <- cbind(S, sx3 = x1^3, sy3 = x2^3, sx2y = x1^2 * x2, sxy2 = x1 * x2^2)
  out <- list()
  for (j in colnames(S)) for (t in 2:TT) { M <- matrix(0, N, TT); M[, t] <- S[, j]; out[[paste0(j, "_", times[t])]] <- M }
  out
}

#' @rdname ocsar_surface_controls
#' @export
ocsar_region_controls <- function(regions, TT, times = seq_len(TT)) {
  if (anyNA(regions)) stop("regions contain NA")
  r0 <- as.character(regions); niv <- sort(unique(r0))
  if (length(niv) < 2) stop("regions must have at least two levels")
  N <- length(r0); out <- list()
  for (r in niv[-1]) for (t in 2:TT) { M <- matrix(0, N, TT); M[, t] <- 1 * (r0 == r); out[[paste0("reg", r, "_", times[t])]] <- M }
  out
}

#' Choose the spatial weight matrix by likelihood
#'
#' Fits the OC-SAR with each candidate \eqn{W} without bootstrap (\code{B = 0}, fast) and the same
#' regressors, and ranks them by AIC (the candidates usually have the same number of parameters, so
#' this is the log-likelihood ranking). Run it with the final specification (leads, \code{surface},
#' \code{regions}, \code{controls}): the preferred \eqn{W} can change with the regional controls.
#' Then estimate the event study at the chosen \eqn{W}, or average across candidates with
#' \code{\link{ocsar_average}}.
#'
#' @inheritParams ocsar
#' @param weights Named list of \code{ocsar_weights} candidates (same units).
#' @param ... Further arguments to \code{\link{ocsar}} (except \code{B}).
#' @return Data frame (sorted by AIC) with W, loglik, npar, AIC, delta_AIC and Akaike weight;
#'   attribute \code{best} holds the name of the preferred W.
#' @examples
#' sim <- ocsar_simulate(side = 10, TT = 10, cohorts = 5, n_seeds = 2, seed = 1)
#' xy <- sim$coords
#' cand <- list(knn4 = ocsar_weights_coords(xy, "knn", k = 4, longlat = FALSE),
#'              knn8 = ocsar_weights_coords(xy, "knn", k = 8, longlat = FALSE))
#' ocsar_choose_w(sim$data, "id", "time", "y", "cohort", cand, k = -3:3)
#' @export
ocsar_choose_w <- function(data, id, time, y, cohort, weights, ...) {
  if (!is.list(weights) || inherits(weights, "ocsar_weights")) stop("weights must be a list of ocsar_weights")
  if (is.null(names(weights))) names(weights) <- paste0("W", seq_along(weights))
  a <- list(...); if (!is.null(a$B)) stop("ocsar_choose_w fits with B = 0; do not pass B")
  fits <- lapply(weights, function(w) ocsar(data, id, time, y, cohort, w, B = 0, ...))
  ll <- vapply(fits, function(f) f$loglik, 0); np <- vapply(fits, function(f) f$npar, 0)
  aic <- -2 * ll + 2 * np; wt <- exp(-(aic - min(aic)) / 2); wt <- wt / sum(wt)
  out <- data.frame(W = names(weights), loglik = ll, npar = np, AIC = aic, delta_AIC = aic - min(aic), weight = wt, row.names = NULL)
  out <- out[order(out$AIC), ]; rownames(out) <- NULL
  attr(out, "best") <- out$W[1]
  out
}
