#' Ridge-regression BLUP of marker effects with REML variance components
#'
#' Fits the mixed model \eqn{y = X\beta + Zu + e}, \eqn{u \sim N(0, V_u I)},
#' \eqn{e \sim N(0, V_e I)} (the random-regression form of genomic prediction,
#' "RR-BLUP"). \eqn{V_u} and \eqn{V_e} are estimated by REML and the marker effects
#' \eqn{u} are their BLUP. It is a drop-in for `rrBLUP::mixed.solve(y, Z, X = X)`
#' (same argument order, same result names and scaling) for the case `K = NULL`,
#' the one genomic selection uses. Unlike [predict_ebv()], which takes a
#' `Population` and *known* variances, this takes plain matrices and *estimates*
#' the variances.
#'
#' The fixed effects are projected out of `y` and `Z` (error contrasts, in an
#' orthonormal basis of `X`), so the REML profile depends on
#' \eqn{\delta = V_e / V_u} only, through the spectrum of the projected
#' \eqn{ZZ'}, and one decomposition serves the whole 1-D search (Kang et al. 2008,
#' EMMA; the same search as the GREML heritability in [simulate_transcriptome()]).
#' The spectrum comes from one symmetric eigendecomposition of the `n x n` matrix
#' when `n <= m`, and from the SVD of `Z` when `n > m` or when the optimum
#' \eqn{\delta} is below `1e-5` of the largest eigenvalue (near-noise-free data,
#' where an eigensolve is not accurate enough). The marker effects are
#' \eqn{u = Z' H^{-1}(y - X\beta)}, \eqn{H = ZZ' + \delta I}. The search runs over
#' \eqn{\delta \in [10^{-9}, 10^{9}]}, the range `mixed.solve()` uses.
#'
#' @param y numeric response, length `n`. `NA` records are dropped (with the
#'   matching rows of `Z` and `X`), as `mixed.solve()` does.
#' @param Z numeric matrix, `n` x `m` (individuals x markers).
#' @param X optional fixed-effects design matrix, `n` x `p`, of full column rank;
#'   default a single intercept column.
#' @return A list with the names `mixed.solve()` uses: `Vu` (marker-effect
#'   variance), `Ve` (residual variance), `beta` (fixed effects, length `p`),
#'   `u` (marker effects, length `m`; named by `colnames(Z)`) and `LL` (the REML
#'   log-likelihood on the scale `mixed.solve()` reports). `lambda` = `Ve / Vu`
#'   is added.
#' @details Markers should be on comparable scales: a singular value of the
#'   projected `Z` below about `max(n, m) * 2e-16` times the Frobenius norm of `Z` is treated as zero
#'   (`mixed.solve()` loses such directions earlier). A constant added to `y`
#'   does not change the fit when the constant is in the span of `X` (the default
#'   intercept): the OLS fit on `X` is removed from `y` internally and added back to
#'   `beta`. The REML profile can be multimodal; every local minimum on an 83-point
#'   grid of `log(delta)` is refined.
#'
#'   On ordinary data (a single REML basin) estimates agree with `mixed.solve()` to its
#'   own optimizer's precision: it searches \eqn{\delta} with `optimize()`'s default
#'   tolerance, this function to about `1e-8`. They need not agree when the profile is
#'   multimodal: `mixed.solve()` searches one bracket and can return the
#'   no-signal bound where this function finds a better interior optimum (higher `LL`).
#'   When `Vu` is estimated at its lower bound (no signal), `Ve / Vu` is the upper
#'   bound `1e9` and `u` is ~0.
#' @references
#' Endelman JB (2011) Ridge regression and other kernels for genomic selection
#'   with R package rrBLUP. \emph{The Plant Genome} 4:250--255.
#'
#' Kang HM et al. (2008) Efficient control of population structure in model
#'   organism association mapping. \emph{Genetics} 178:1709--1723.
#'   \doi{10.1534/genetics.107.080101} (page numbers not verified)
#' @seealso [predict_ebv()], [g_matrix()]
#' @export
#' @examples
#' set.seed(1)
#' Z <- matrix(rbinom(60 * 200, 2, 0.4) - 0.8, 60, 200)
#' y <- drop(Z[, 1:10] %*% rnorm(10, sd = 0.5)) + rnorm(60)
#' fit <- fit_rrblup(y, Z)
#' c(fit$Vu, fit$Ve)
#' cor(drop(Z %*% fit$u), y)
fit_rrblup <- function(y, Z, X = NULL) {
  if (!is.numeric(y)) stop("fit_rrblup(): `y` must be numeric.", call. = FALSE)
  if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != length(y)) {
    stop("fit_rrblup(): `Z` must be a numeric matrix with length(y) rows.",
         call. = FALSE)
  }
  if (is.null(X)) X <- matrix(1, length(y), 1L, dimnames = list(NULL, "(Intercept)"))
  X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X) != length(y)) {
    stop("fit_rrblup(): `X` must be a numeric matrix with length(y) rows.",
         call. = FALSE)
  }
  ok <- !is.na(y)
  y <- as.numeric(y[ok]); Z <- Z[ok, , drop = FALSE]; X <- X[ok, , drop = FALSE]
  if (any(!is.finite(Z)) || any(!is.finite(X)) || any(!is.finite(y))) {
    stop("fit_rrblup(): `y`, `Z` and `X` must be finite (only `y` may be NA).",
         call. = FALSE)
  }
  n <- length(y); m <- ncol(Z); p <- ncol(X); df <- n - p
  qrX <- qr(X)
  if (qrX$rank < p) stop("fit_rrblup(): `X` is not of full column rank.", call. = FALSE)
  if (df < 1L) stop("fit_rrblup(): need more records than fixed effects.", call. = FALSE)

  # Error-contrast form (as mixed.solve() uses): the fixed effects are projected out
  # of y and Z in an orthonormal basis of col(X) (X = Q Rx), so neither an
  # ill-conditioned design, a large mean, nor markers inside col(X) can contaminate
  # the REML spectrum. With Zp = (I - QQ')Z, yr = (I - QQ')y the restricted
  # likelihood is that of yr ~ N(0, Vu (Zp Zp' + delta I)) on the (n - p)-dim complement.
  cn <- colnames(X); Rx <- qr.R(qrX); Q <- qr.Q(qrX)
  # two projection passes ("twice is enough"): the second removes the col(X) part
  # the first leaves in rounding, which matters when Z lies (nearly) inside col(X)
  yr <- y - drop(Q %*% crossprod(Q, y)); yr <- yr - drop(Q %*% crossprod(Q, yr))
  Zp <- Z - Q %*% crossprod(Q, Z); Zp <- Zp - Q %*% crossprod(Q, Zp)
  zscale <- sqrt(sum(Z^2))                # scale of the unprojected markers

  # Spectral decomposition of Kp = Zp Zp' on its range in that complement: U1
  # orthonormal, xi > 0. Fast route (n <= m): the eigenvectors of Kp + big QQ'
  # without the top p (the col(X) directions, pushed to one isolated eigenvalue).
  # Accurate route: the left singular vectors of Zp with d > tol (an SVD keeps
  # small singular values at relative accuracy where an eigensolve of Zp Zp' has
  # only absolute error ~1e-16 ||Kp||); used for n > m, and as the fallback when
  # the fast route's optimum delta is within 1e-5 of its eigenvalue scale, where that error shows.
  decompose <- function(use_svd) {
    if (!use_svd) {
      K <- tcrossprod(Zp)
      # an eigenvalue above every one of Kp (trace(Kp) <= |Z|_F^2), scale-natural even
      # when Zp is rounding noise (Z inside col(X))
      big <- 2 * zscale^2; if (!(big > 0)) big <- 1
      e <- eigen(K + big * tcrossprod(Q), symmetric = TRUE)
      return(list(xi = pmax(e$values[-seq_len(p)], 0),
                  U1 = e$vectors[, -seq_len(p), drop = FALSE], big = big))
    }
    sv <- svd(Zp, nu = min(n, m), nv = 0)
    keep <- sv$d > zscale * max(n, m) * .Machine$double.eps
    list(xi = sv$d[keep]^2, U1 = sv$u[, keep, drop = FALSE], big = Inf)
  }
  reml <- function(dec) {
    xi <- dec$xi; U1 <- dec$U1
    eta <- drop(crossprod(U1, yr))
    # directions of the complement outside range(Zp) have eigenvalue 0 and enter as
    # one exact sum over the residual of yr
    c0 <- max(n - p - length(xi), 0L)
    ss0 <- if (c0 > 0L) sum((yr - drop(U1 %*% eta))^2) else 0
    # restricted objective (mixed.solve()'s scale) at one delta
    parts <- function(d) {
      rss <- sum(eta^2 / (xi + d)) + ss0 / d       # GLS residual sum of squares
      if (!is.finite(rss) || rss <= 0) return(NULL)
      list(rss = rss, obj = df * log(rss) + sum(log(xi + d)) + c0 * log(d))
    }
    negll <- function(ld) { s <- parts(exp(ld)); if (is.null(s)) 1e10 else s$obj }
    bnd <- log(c(1e-9, 1e9))
    s <- .reml_search(negll, grid = seq(bnd[1], bnd[2], length.out = 83L),
                      bounds = bnd, tol = 1e-10)
    d <- exp(s$ld); f <- parts(d)
    if (is.null(f)) stop("fit_rrblup(): the REML fit is numerically degenerate.", call. = FALSE)
    list(d = d, f = f, eta = eta, xi = xi, U1 = U1, big = dec$big)
  }
  fast <- n <= m
  r <- reml(decompose(!fast))
  if (fast && r$d < 1e-5 * r$big) r <- reml(decompose(TRUE))
  d <- r$d; f <- r$f; eta <- r$eta; xi <- r$xi; U1 <- r$U1
  # u = Zp' (Zp Zp' + delta I)^-1 yr; the GLS fixed effects solve Q'(y - Z u) = Rx beta
  u <- drop(crossprod(Zp, U1 %*% (eta / (xi + d))))
  beta <- drop(backsolve(Rx, crossprod(Q, y - drop(Z %*% u))))
  Vu <- f$rss / df
  obj <- f$obj
  names(u) <- colnames(Z); names(beta) <- cn
  list(Vu = Vu, Ve = d * Vu, beta = beta, u = u,
       LL = -0.5 * (obj + df + df * log(2 * pi / df)), lambda = d)
}
