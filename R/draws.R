#' Bootstrap replications of the causal effect map
#'
#' Rebuilds the unit-by-period map of causal effects for each bootstrap replication of an
#' OC-SAR fit, as the impulse response evaluated at \eqn{\hat\theta + (\theta_b - \bar\theta)}.
#' These are exactly the replications behind \code{se_map}: the standard deviation of the
#' draws across replications reproduces \code{object$se_map}. Any summary of the map (local
#' clusters, averages by distance band, rankings) can then get a bootstrap distribution, for
#' example the share of replications in which a unit stays in the same LISA cluster, or a
#' percentile interval for the mean spillover at a given distance.
#'
#' @param object An \code{ocsar} object fitted with ondacausal 0.3.1 or later (it stores
#'   \code{theta_dev}).
#' @param weights The \code{ocsar_weights} object used in the fit (the fit does not store W).
#' @param times Periods to return (values of \code{object$times}); \code{NULL} returns all.
#' @param draws Indices of the replications to use; \code{NULL} uses all \code{B}.
#' @param fun Optional function applied to each replication's map (an N x length(times)
#'   matrix with units in rows). When given, the function returns the list of its results
#'   instead of the full array, which saves memory for large panels.
#' @return Without \code{fun}, an array N x length(times) x length(draws) of total causal
#'   effects (direct and spillover; the same quantity as \code{object$E}). With \code{fun},
#'   a list with one element per replication.
#' @examples
#' sim <- ocsar_simulate(side = 10, TT = 10, seed = 1)
#' fit <- ocsar(sim$data, "id", "time", "y", "cohort", sim$weights, k = -3:3, B = 19)
#' D <- ocsar_map_draws(fit, sim$weights, times = max(fit$times))
#' all.equal(apply(D[, 1, ], 1, sd), unname(fit$se_map[, length(fit$times)]))
#' @export
ocsar_map_draws <- function(object, weights, times = NULL, draws = NULL, fun = NULL) {
  if (!inherits(object, "ocsar")) stop("'object' must be an ocsar fit")
  if (is.null(object$theta_dev)) stop("the fit has no bootstrap replications of theta: refit with ondacausal >= 0.3.1")
  if (!inherits(weights, "ocsar_weights")) stop("'weights' must come from ocsar_weights()")
  W <- weights$W; N <- length(object$units); TT <- length(object$times)
  if (nrow(W) != N) stop("weights and the fit have different numbers of units")
  jt <- if (is.null(times)) seq_len(TT) else match(times, object$times)
  if (anyNA(jt)) stop("'times' must be periods of the fit")
  B <- ncol(object$theta_dev); bsel <- if (is.null(draws)) seq_len(B) else draws
  if (any(bsel < 1 | bsel > B)) stop("'draws' must be between 1 and ", B)
  g <- object$entry; tr <- is.finite(g); lab <- object$labels; th <- object$theta
  pa <- object$options$pool_after; tt <- 2:TT
  ip <- which(lab$type %in% c("delta", "gamma"))
  rel <- outer(g, tt, function(g, t) t - g)
  cols <- lapply(ip, function(j) {                         # impulse regressors, as in the engine
    L <- lab[j, ]
    hit <- if (!is.null(pa) && L$k == pa) rel >= L$k else rel == L$k
    M <- if (is.na(L$cohort)) 1 * (hit & tr) else 1 * (hit & g == L$cohort)
    if (L$type == "gamma") M <- as.matrix(W %*% M)
    Matrix::Matrix(as.vector(M), sparse = TRUE)
  })
  Zp <- do.call(cbind, cols)
  one <- function(b) {
    tc <- th + object$theta_dev[, b]
    LU <- lu(Diagonal(N) - tc[1] * W); Ip <- matrix(as.vector(Zp %*% tc[3 + ip]), N)
    a <- rep(0, N); E <- matrix(0, N, TT)
    for (j in seq_along(tt)) { a <- as.vector(solve(LU, tc[2] * a + tc[3] * as.vector(W %*% a) + Ip[, j])); E[, tt[j]] <- a }
    E <- E[, jt, drop = FALSE]; dimnames(E) <- list(object$units, object$times[jt]); E
  }
  if (!is.null(fun)) return(lapply(bsel, function(b) fun(one(b))))
  out <- array(NA_real_, c(N, length(jt), length(bsel)), dimnames = list(object$units, object$times[jt], NULL))
  for (b in seq_along(bsel)) out[, , b] <- one(bsel[b])
  out
}
