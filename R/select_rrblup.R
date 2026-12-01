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
#' The REML profile depends on \eqn{\delta = V_e / V_u} only, through the
#' eigenvalues of \eqn{K = ZZ'}, so one symmetric eigendecomposition serves the
#' whole 1-D search (Kang et al. 2008, EMMA; the same search as the GREML
#' heritability in [simulate_transcriptome()]). The spectrum comes from
#' \eqn{ZZ'} (`n x n`, one symmetric eigendecomposition) when `n <= m` and from the
#' SVD of `Z` otherwise; the marker effects are back-solved as \eqn{u = Z' H^{-1}(y - X\beta)},
#' \eqn{H = ZZ' + \delta I}. The search runs over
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
#' @details Markers should be on comparable scales: for `n > m` a singular value of
#'   `Z` below about `max(n, m) * 2e-16` of the largest is treated as zero; for
#'   `n <= m` the `ZZ'` eigenvalues carry an absolute error of about `1e-16` of the
#'   largest, so a direction that small is not resolved (`mixed.solve()` loses such
#'   directions earlier). A constant added to `y`
#'   does not change the fit when the constant is in the span of `X` (the default
#'   intercept): the OLS fit on `X` is removed from `y` internally and added back to
#'   `beta`. The REML profile can be multimodal; every local minimum on an 83-point
#'   grid of `log(delta)` is refined.
#'
#'   Estimates agree with `mixed.solve()` to its own optimizer's
#'   precision: it searches \eqn{\delta} with `optimize()`'s default tolerance, this
#'   function to about `1e-8`. When `Vu` is estimated at its lower bound (no
#'   signal), `Ve / Vu` is the upper bound `1e9` and `u` is ~0.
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

  # Work in an orthonormal basis of col(X) (X = Q R; beta = R^-1 beta_q), so an
  # ill-conditioned design cannot cost precision.
  cn <- colnames(X); Rx <- qr.R(qrX); X <- qr.Q(qrX)
  # y -> y - X b0 is absorbed by beta -> beta - b0 for any b0 (REML is invariant):
  # remove the OLS fit so a large mean (or any large X effect) costs no precision
  b0 <- drop(crossprod(X, y)); y <- y - drop(X %*% b0)

  # Spectral decomposition of K = ZZ' on its range: U1 (n x r) orthonormal, xi > 0
  # (n <= m: all n eigenvectors of ZZ'; n > m: the left singular vectors of Z with
  # d > tol). Directions outside the range have K-eigenvalue 0.
  if (n <= m) {
    e <- eigen(tcrossprod(Z), symmetric = TRUE)
    xi <- pmax(e$values, 0); U1 <- e$vectors
  } else {
    # SVD of Z, not eigen(Z'Z): U1 stays orthonormal and small singular values
    # keep their relative accuracy (squaring the spectrum loses both)
    sv <- svd(Z, nu = m, nv = 0)
    keep <- sv$d > sv$d[1L] * max(n, m) * .Machine$double.eps
    xi <- sv$d[keep]^2; U1 <- sv$u[, keep, drop = FALSE]
  }
  Xr <- crossprod(U1, X); eta <- drop(crossprod(U1, y))
  # the null part (n - r directions, K-eigenvalue 0) enters as exact sums over
  # its residual; empty when K has full rank n
  c0 <- n - length(xi)
  if (c0 > 0L) {
    X0 <- X - U1 %*% Xr; y0 <- y - drop(U1 %*% eta)
    XtX0 <- crossprod(X0); Xty0 <- drop(crossprod(X0, y0))
  } else {
    X0 <- matrix(0, 1L, p); y0 <- 0; XtX0 <- matrix(0, p, p); Xty0 <- numeric(p)
  }
  # Everything at one delta: the GLS system of H = K + delta I, rotated to U.
  parts <- function(d) {
    w <- 1 / (xi + d)
    A <- crossprod(Xr, w * Xr) + XtX0 / d
    b <- drop(crossprod(Xr, w * eta)) + Xty0 / d
    R <- tryCatch(chol(A), error = function(e) NULL)
    if (is.null(R)) return(NULL)
    beta <- backsolve(R, backsolve(R, b, transpose = TRUE))
    # GLS residual sum of squares from the residuals themselves: the expanded
    # form cc - b'A^-1 b cancels catastrophically when y has a large mean
    rss <- sum(w * (eta - drop(Xr %*% beta))^2) + sum((y0 - drop(X0 %*% beta))^2) / d
    if (!is.finite(rss) || rss <= 0) return(NULL)
    list(w = w, R = R, b = b, beta = beta, rss = rss,
         obj = df * log(rss) + sum(log(xi + d)) + c0 * log(d) + 2 * sum(log(diag(R))))
  }
  negll <- function(ld) { s <- parts(exp(ld)); if (is.null(s)) 1e10 else s$obj }
  bnd <- log(c(1e-9, 1e9))
  s <- .reml_search(negll, grid = seq(bnd[1], bnd[2], length.out = 83L),
                    bounds = bnd, tol = 1e-10)
  d <- exp(s$ld); f <- parts(d)
  if (is.null(f)) stop("fit_rrblup(): the REML fit is numerically degenerate.", call. = FALSE)
  beta <- drop(f$beta)
  u <- drop(crossprod(Z, U1 %*% (f$w * (eta - drop(Xr %*% beta)))))
  Vu <- f$rss / df
  # log|A| in the orthonormal basis already omits log|X'X|, as `mixed.solve()` does
  obj <- f$obj
  beta <- drop(backsolve(Rx, beta + b0))            # original y and design
  names(u) <- colnames(Z); names(beta) <- cn
  list(Vu = Vu, Ve = d * Vu, beta = beta, u = u,
       LL = -0.5 * (obj + df + df * log(2 * pi / df)), lambda = d)
}
