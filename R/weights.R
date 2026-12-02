#' Spatial weights for the OC-SAR model
#'
#' Builds a row-standardised spatial weight matrix from a symmetric adjacency
#' (binary or weighted) and pre-computes its eigenvalues, needed by the
#' concentrated likelihood. With a symmetric \eqn{K}, \eqn{W = D^{-1}K} has the
#' real eigenvalues of \eqn{D^{-1/2} K D^{-1/2}}.
#'
#' @param A Square adjacency matrix (base or \code{Matrix}). It is symmetrised
#'   (elementwise maximum); units without neighbours are not allowed.
#' @param binary If \code{TRUE} (default) every non-zero entry becomes 1; if
#'   \code{FALSE} the entries are kept as weights (for distance decay).
#' @return A list of class \code{ocsar_weights} with \code{W}, \code{lam} and
#'   \code{A} (the binary support, used to define the rings of neighbours).
#' @examples
#' A <- ocsar_grid_adjacency(5)
#' Wl <- ocsar_weights(A)
#' range(Wl$lam)
#' @export
ocsar_weights <- function(A, binary = TRUE) {
  K <- methods::as(Matrix::Matrix(A, sparse = TRUE), "CsparseMatrix")
  if (anyNA(K@x)) stop("weights contain NA")
  if (any(K@x < 0)) stop("weights must be non-negative")
  if (binary) K <- methods::as(1 * (K != 0), "CsparseMatrix")
  Kt <- Matrix::t(K); K <- (K + Kt + abs(K - Kt)) / 2          # elementwise maximum, kept sparse
  diag(K) <- 0; K <- Matrix::drop0(K)
  d <- Matrix::rowSums(K)
  if (any(d == 0)) stop("some units have no neighbours; connect them before estimating")
  W <- methods::as(Diagonal(x = 1 / d) %*% K, "CsparseMatrix")
  S <- Diagonal(x = 1 / sqrt(d)) %*% K %*% Diagonal(x = 1 / sqrt(d))
  lam <- eigen(as.matrix(S), symmetric = TRUE, only.values = TRUE)$values
  Ab <- methods::as(1 * (K != 0), "CsparseMatrix")
  structure(list(W = W, lam = lam, A = Ab), class = "ocsar_weights")
}

#' Queen adjacency on a regular grid
#'
#' @param side Number of cells per side; the grid has \code{side^2} units,
#'   ordered with x varying fastest.
#' @return A sparse binary adjacency matrix.
#' @export
ocsar_grid_adjacency <- function(side) {
  xy <- expand.grid(x = seq_len(side), y = seq_len(side)); N <- nrow(xy)
  A <- matrix(0, N, N)
  for (i in seq_len(N)) {
    dx <- abs(xy$x - xy$x[i]); dy <- abs(xy$y - xy$y[i])
    A[i, dx <= 1 & dy <= 1 & !(dx == 0 & dy == 0)] <- 1
  }
  methods::as(Matrix::Matrix(A), "CsparseMatrix")
}

# distances from unit i to all units (km for longlat, else Euclidean)
dist_row <- function(xy, i, longlat) {
  if (longlat) {
    r <- pi / 180
    a <- sin((xy[, 2] - xy[i, 2]) * r / 2)^2 + cos(xy[i, 2] * r) * cos(xy[, 2] * r) * sin((xy[, 1] - xy[i, 1]) * r / 2)^2
    12742 * asin(pmin(1, sqrt(a)))
  } else sqrt((xy[, 1] - xy[i, 1])^2 + (xy[, 2] - xy[i, 2])^2)
}

#' Spatial weights from coordinates
#'
#' Builds OC-SAR weights from point coordinates (for example municipal
#' centroids) without external dependencies.
#'
#' @param coords Two-column matrix (longitude, latitude) or (x, y), one row per unit,
#'   in the order of \code{units} in \code{\link{ocsar}}.
#' @param method \code{"knn"} (k nearest neighbours, symmetrised), \code{"band"}
#'   (all units within \code{d}; isolated units get their nearest neighbour) or
#'   \code{"decay"} (support of \code{"knn"} or \code{"band"} with weights
#'   \eqn{\exp(-d_{ij}/h)}).
#' @param k Number of neighbours for \code{"knn"} (and for the \code{"decay"}
#'   support when \code{d} is \code{NULL}).
#' @param d Distance band (km if \code{longlat}).
#' @param h Decay scale for \code{"decay"} (same unit as the distances).
#' @param longlat Great-circle distances in km (\code{TRUE}) or Euclidean.
#' @return An \code{ocsar_weights} object.
#' @examples
#' xy <- cbind(runif(50), runif(50))
#' Wk <- ocsar_weights_coords(xy, "knn", k = 5, longlat = FALSE)
#' Wd <- ocsar_weights_coords(xy, "decay", k = 8, h = 0.1, longlat = FALSE)
#' @export
ocsar_weights_coords <- function(coords, method = c("knn", "band", "decay"), k = 8, d = NULL,
                                 h = NULL, longlat = TRUE) {
  method <- match.arg(method); xy <- as.matrix(coords); N <- nrow(xy)
  if (method == "band" && is.null(d)) stop("method = 'band' needs d")
  if (method == "decay" && is.null(h)) stop("method = 'decay' needs h")
  ii <- jj <- xx <- vector("list", N)
  for (i in seq_len(N)) {
    di <- dist_row(xy, i, longlat); di[i] <- Inf
    nb <- if (!is.null(d) && method != "knn") which(di <= d) else order(di)[seq_len(min(k, N - 1))]
    if (!length(nb)) nb <- which.min(di)
    ii[[i]] <- rep(i, length(nb)); jj[[i]] <- nb
    xx[[i]] <- if (method == "decay") exp(-di[nb] / h) else rep(1, length(nb))
  }
  K <- sparseMatrix(unlist(ii), unlist(jj), x = unlist(xx), dims = c(N, N))
  ocsar_weights(K, binary = method != "decay")
}

#' Convex combination of spatial weight matrices
#'
#' \eqn{W(\omega) = \sum_m \omega_m W_m}, with \eqn{\omega_m \ge 0} and \eqn{\sum_m \omega_m = 1}. Each
#' \eqn{W_m} is row-standardised, so \eqn{W(\omega)} is too. The log-determinant
#' \eqn{\log|I - \rho W(\omega)|} is computed by sparse LU on a grid of \eqn{\rho} and interpolated.
#'
#' @param wlist List of \code{ocsar_weights} objects on the same units.
#' @param omega Non-negative weights summing to one.
#' @param n_grid Points of the \eqn{\rho} grid for the log-determinant.
#' @return An \code{ocsar_weights} object (with \code{omega} and a \code{logdet} function).
#' @export
ocsar_weights_mix <- function(wlist, omega, n_grid = 41) {
  if (length(wlist) != length(omega) || any(omega < 0) || abs(sum(omega) - 1) > 1e-8) stop("omega must be non-negative, sum to one and match wlist")
  N <- nrow(wlist[[1]]$W)
  W <- Reduce(`+`, Map(function(w, o) o * w$W, wlist, omega)); W <- methods::as(Matrix::drop0(W), "CsparseMatrix")
  A <- methods::as(1 * (Reduce(`+`, Map(function(w, o) (o > 0) * w$A, wlist, omega)) > 0), "CsparseMatrix")
  if (sum(omega > 0) == 1) { w <- wlist[[which(omega > 0)]]; w$omega <- omega; return(w) }
  rg <- sort(unique(c(seq(-0.99, 0.9, length.out = n_grid), 1 - exp(seq(log(0.1), log(0.01), length.out = 12))))); I <- Diagonal(N)
  ld <- vapply(rg, function(r) as.numeric(Matrix::determinant(I - r * W, logarithm = TRUE)$modulus), 0)
  # a row-stochastic W always has the eigenvalue 1: interpolate logdet - log(1 - rho), which is smooth
  sf <- stats::splinefun(rg, ld - log(1 - rg), method = "natural")
  structure(list(W = W, lam = NULL, A = A, logdet = function(r) sf(r) + log(1 - r), omega = omega),
            class = "ocsar_weights")
}