# Internal engine of the OC-SAR estimator

#' @importFrom Matrix Diagonal lu solve rowSums sparseMatrix
#' @importFrom stats optimize sd kmeans quantile pnorm rnorm pf pchisq qnorm cov
NULL

utils::globalVariables(".data")

# two-way within transformation of an N x T matrix (balanced panel)
dm <- function(M) M - rowMeans(M) - rep(colMeans(M), each = nrow(M)) + mean(M)

# log|I - rho W|: from the eigenvalues, or from a stored function (convex combinations of W)
logdet <- function(r, Wl) if (!is.null(Wl$logdet)) Wl$logdet(r) else sum(log(1 - r * Wl$lam))
rho_lower <- function(Wl) if (!is.null(Wl$logdet)) -0.99 else max(-0.99, 1 / min(Wl$lam) + 1e-3)

# concentrated QML in rho, given the residuals of y and Wy on the other regressors
concentrate_rho <- function(e0, e1, Tn, Wl) {
  a <- sum(e0^2); b <- sum(e0 * e1); c <- sum(e1^2); n <- length(e0)
  ll <- function(r) -(n / 2) * log((a - 2 * r * b + r^2 * c) / n) + Tn * logdet(r, Wl)
  optimize(ll, c(rho_lower(Wl), 0.99), maximum = TRUE)$maximum
}

# Y: N x TT | g: entry column (Inf = never treated) | summ: function(Epost, Epre) -> named vector
# offset: N x TT matrix H added to the structural equation (a hypothesised violation of SFPT)
# sens_H: list of N x TT matrices; for each, point estimates and draws are recomputed with the
#         bootstrap bias shift and deviations of the main fit (first-order sensitivity analysis)
# trend_test: also estimate a common differential linear trend of the treated (lambda) and its
#             bootstrap standard error, the benchmark for the sensitivity analysis
# pool_after: impulses with k >= pool_after are pooled into one (parametric tail)
ocsar_engine <- function(Y, Wl, g, summ, extra = list(), kpre = -4:-2, B = 99, cluster = NULL,
                         seed = 1, verbose = TRUE, saturated = TRUE, df_correct = TRUE,
                         pool_after = NULL, offset = NULL, sens_H = NULL, trend_test = FALSE, cores = 1, rho_groups = NULL) {
  set.seed(seed)
  N <- nrow(Y); TT <- ncol(Y); tt <- 2:TT; Tn <- length(tt); W <- Wl$W
  tr <- is.finite(g); coh <- sort(unique(g[tr]))
  rel <- outer(g, tt, function(g, t) t - g)
  kmax <- function(c) if (is.null(pool_after)) TT - c else min(TT - c, pool_after)
  imp <- if (saturated) lapply(coh, function(c) data.frame(cohort = c, k = 0:kmax(c)))
         else list(data.frame(cohort = NA, k = 0:kmax(min(coh))))
  lab <- rbind(data.frame(type = "lead", cohort = NA, k = kpre),
               cbind(type = "delta", do.call(rbind, imp)), cbind(type = "gamma", do.call(rbind, imp)))
  lab$name <- NA_character_
  Zl <- lapply(seq_len(nrow(lab)), function(j) {
    L <- lab[j, ]
    hit <- if (L$type != "lead" && !is.null(pool_after) && L$k == pool_after) rel >= L$k else rel == L$k
    M <- if (L$type == "lead" || is.na(L$cohort)) 1 * (hit & tr) else 1 * (hit & g == L$cohort)
    if (L$type == "gamma") M <- as.matrix(W %*% M)
    M
  })
  if (length(extra)) {
    Zl <- c(Zl, lapply(extra, function(M) M[, tt, drop = FALSE]))
    lab <- rbind(lab, data.frame(type = "extra", cohort = NA, k = NA, name = names(extra)))
  }
  Zraw <- sapply(Zl, as.vector); rm(Zl)
  Zd <- apply(Zraw, 2, function(v) as.vector(dm(matrix(v, N))))
  keep <- colSums(Zd^2) > 1e-10; Zraw <- Zraw[, keep, drop = FALSE]; Zd <- Zd[, keep, drop = FALSE]; lab <- lab[keep, ]
  QZ <- qr(Zd)
  if (QZ$rank < ncol(Zd)) {
    piv <- QZ$pivot[seq_len(QZ$rank)]; Zraw <- Zraw[, piv]; Zd <- Zd[, piv]; lab <- lab[piv, ]; QZ <- qr(Zd)
  }
  # augmented design with a common differential trend of the treated (benchmark lambda)
  QT <- NULL
  if (trend_test) {
    ht <- as.vector(dm(outer(1 * tr, tt)))
    QT <- qr(cbind(Zd, ht)); if (QT$rank <= ncol(Zd)) QT <- NULL
  }
  H0 <- if (is.null(offset)) matrix(0, N, TT) else offset
  WM <- function(M) as.matrix(W %*% M)
  vmat <- function(Yf, H) {
    Yt <- Yf[, tt]; Yl <- Yf[, tt - 1]
    cbind(as.vector(dm(Yt - H[, tt])), as.vector(dm(WM(Yt))), as.vector(dm(Yl)), as.vector(dm(WM(Yl))))
  }
  fitf <- function(Yf, H = H0, Q = QZ, ll = FALSE) {
    V <- vmat(Yf, H); R <- qr.resid(Q, V); ql <- qr(R[, 3:4])
    e0 <- qr.resid(ql, R[, 1]); e1 <- qr.resid(ql, R[, 2])
    r <- concentrate_rho(e0, e1, Tn, Wl)
    te <- drop(qr.coef(ql, R[, 1])) - r * drop(qr.coef(ql, R[, 2]))
    te <- pmin(pmax(te, -2), 2)          # compact parameter space (Proposition A.2); never binds in practice
    bz <- drop(qr.coef(Q, V[, 1] - r * V[, 2] - te[1] * V[, 3] - te[2] * V[, 4]))
    out <- c(rho = r, tau = te[1], eta = te[2], bz)
    if (ll) attr(out, "loglik") <- -(length(e0) / 2) * log(sum((e0 - r * e1)^2) / length(e0)) +
      Tn * logdet(r, Wl)
    out
  }
  effects <- function(th) {
    LU <- lu(Diagonal(N) - th[1] * W); bz <- th[-(1:3)]
    ip <- lab$type %in% c("delta", "gamma"); iq <- lab$type == "lead"
    Ip <- matrix(Zraw %*% ifelse(ip, bz, 0), N); Iq <- matrix(Zraw %*% ifelse(iq, bz, 0), N)
    Ep <- Eq <- matrix(0, N, TT); a <- b <- rep(0, N)
    for (j in seq_along(tt)) {
      a <- as.vector(solve(LU, th[2] * a + th[3] * as.vector(W %*% a) + Ip[, j]))
      b <- as.vector(solve(LU, th[2] * b + th[3] * as.vector(W %*% b) + Iq[, j]))
      Ep[, tt[j]] <- a; Eq[, tt[j]] <- b
    }
    list(post = Ep, pre = Eq)
  }
  if (!is.null(rho_groups)) {                         # likelihood with one rho per group (no bootstrap)
    Yt <- Y[, tt]; Yl <- Y[, tt - 1]; gf <- as.integer(factor(rho_groups)); G <- max(gf)
    WYt <- WM(Yt)
    V <- cbind(as.vector(dm(Yt - H0[, tt])), sapply(seq_len(G), function(h) as.vector(dm(WYt * (gf == h)))),
               as.vector(dm(Yl)), as.vector(dm(WM(Yl))))
    R <- qr.resid(QZ, V); ql <- qr(R[, G + 2:3]); Ec <- qr.resid(ql, R[, 1:(G + 1)])
    n <- nrow(Ec); I <- Diagonal(N)
    nll <- function(r) {
      ld <- tryCatch(as.numeric(Matrix::determinant(I - Diagonal(x = r[gf]) %*% W, logarithm = TRUE)$modulus),
                     error = function(e) -Inf)
      e <- Ec[, 1] - Ec[, -1, drop = FALSE] %*% r
      (n / 2) * log(sum(e^2) / n) - Tn * ld
    }
    r0 <- rep(concentrate_rho(Ec[, 1], rowSums(Ec[, -1, drop = FALSE]), Tn, Wl), G)
    op <- stats::optim(r0, nll, method = "L-BFGS-B", lower = -0.95, upper = 0.95)
    names(op$par) <- paste0("rho_", levels(factor(rho_groups)))
    return(list(loglik = -op$value, rho = op$par, npar = ncol(Zd) + G + 2))
  }
  th <- fitf(Y, ll = TRUE); loglik <- attr(th, "loglik"); attr(th, "loglik") <- NULL
  names(th)[1:3] <- c("rho", "tau", "eta")
  if (B == 0) return(list(loglik = loglik, theta_raw = th, npar = length(th)))   # profile likelihood only
  lam_hat <- if (!is.null(QT)) { f <- fitf(Y, Q = QT); f[length(f)] } else NA
  if (verbose) message(sprintf("QML: rho = %.3f, tau = %.3f, eta = %.3f", th[1], th[2], th[3]))
  A <- Diagonal(N) - th[1] * W; LU <- lu(A); Xg <- matrix(Zraw %*% th[-(1:3)], N)
  U <- as.matrix(A %*% Y[, tt]) - th[2] * Y[, tt - 1] - th[3] * WM(Y[, tt - 1]) - Xg - H0[, tt]
  mu <- rowMeans(U) - mean(U); al <- colMeans(U); E <- U - mu - rep(al, each = N)
  # degrees of freedom of the within transformation and of the regressors: without this the
  # bootstrap underestimates the variance and the placebo test over-rejects
  if (df_correct) E <- E * sqrt(length(E) / ((N - 1) * (Tn - 1) - ncol(Zraw) - 3))
  cl_id <- if (!is.null(cluster)) as.integer(factor(cluster)) else NULL
  onerep <- function(bb) {
    Es <- if (is.null(cl_id)) matrix(sample(E, length(E), replace = TRUE), N)
          else E * sample(c(-1, 1), max(cl_id), replace = TRUE)[cl_id]
    Ys <- Y
    for (j in seq_along(tt)) Ys[, tt[j]] <- as.vector(solve(LU, th[2] * Ys[, tt[j] - 1] +
      th[3] * as.vector(W %*% Ys[, tt[j] - 1]) + Xg[, j] + H0[, tt[j]] + mu + al[j] + Es[, j]))
    lb <- if (!is.null(QT)) { f <- fitf(Ys, Q = QT); f[length(f)] } else NA_real_
    c(fitf(Ys), lb)
  }
  if (cores > 1) {                                   # PSOCK workers; reproducible given seed and cores
    cl <- parallel::makeCluster(cores); on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, requireNamespace("Matrix", quietly = TRUE))
    parallel::clusterSetRNGStream(cl, seed)
    out <- parallel::parLapply(cl, seq_len(B), onerep)
  } else out <- lapply(seq_len(B), function(bb) {
    if (verbose && bb %% 20 == 0) message("bootstrap ", bb, "/", B); onerep(bb) })
  out <- do.call(cbind, out); sims <- out[-nrow(out), , drop = FALSE]; lam_b <- out[nrow(out), ]
  shift <- th - rowMeans(sims)                       # Everaert-Pozzi bias correction
  clamp <- function(x) { x[1] <- min(max(x[1], -0.95), 0.95); x }
  thb <- clamp(th + shift); names(thb) <- names(th)
  dev <- sims - rowMeans(sims)
  run <- function(tc, map = FALSE) {
    ef <- effects(tc); point <- summ(ef$post, ef$pre)
    s1 <- s2 <- matrix(0, N, TT)
    draws <- sapply(seq_len(B), function(bb) {
      e <- effects(tc + dev[, bb]); if (map) { s1 <<- s1 + e$post; s2 <<- s2 + e$post^2 }; summ(e$post, e$pre)
    })
    draws <- matrix(draws, nrow = length(point), dimnames = list(names(point), NULL))
    list(point = point, draws = draws, se = apply(draws, 1, sd, na.rm = TRUE), ef = ef,
         se_map = if (map) sqrt(pmax(s2 / B - (s1 / B)^2, 0)) * sqrt(B / (B - 1)))
  }
  main <- run(thb, map = TRUE)
  # joint test of the placebo leads: bootstrap covariance, Hotelling T2 critical value
  il <- 3 + which(lab$type == "lead"); p <- length(il)
  Vl <- if (p) stats::cov(t(sims[il, , drop = FALSE])) else NULL
  wald <- if (p) tryCatch(drop(t(thb[il]) %*% solve(Vl, thb[il])), error = function(e) NA) else NA
  p_wald <- if (is.na(wald) || B <= p) NA else pf(wald * (B - p) / (p * (B - 1)), p, B - p, lower.tail = FALSE)
  sens <- NULL
  if (length(sens_H)) sens <- lapply(sens_H, function(H) {
    tc <- clamp(fitf(Y, H = H0 + H) + shift); r <- run(tc); list(point = r$point, se = r$se, draws = r$draws)
  })
  list(theta_raw = th, theta = thb, se_theta = apply(sims, 1, sd), labels = lab, point = main$point,
       se = main$se, draws = main$draws, E = main$ef$post, Epre = main$ef$pre, se_map = main$se_map,
       loglik = loglik, npar = length(th), wald = wald, p_wald = p_wald, n_leads = p, Vl = Vl,
       lambda_hat = unname(lam_hat) - if (all(is.na(lam_b))) 0 else mean(lam_b, na.rm = TRUE), lambda_se = if (all(is.na(lam_b))) NA else sd(lam_b, na.rm = TRUE),
       sensitivity = sens, B = B, residuals = E, theta_dev = dev)
}
