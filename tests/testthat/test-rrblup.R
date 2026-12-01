# fit_rrblup(): REML ridge-regression BLUP (DECISION-052). Oracle: rrBLUP::mixed.solve().

sim_rr <- function(n, m, h2, seed, nq = 10) {
  set.seed(seed)
  Z <- matrix(rbinom(n * m, 2, 0.4) - 0.8, n, m, dimnames = list(NULL, paste0("m", seq_len(m))))
  g <- drop(Z[, seq_len(nq)] %*% rnorm(nq))
  list(Z = Z, y = sqrt(h2) * g / sd(g) + rnorm(n, sd = sqrt(1 - h2)) + 3)
}

rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-12 * max(abs(b))))

# dense restricted objective (mixed.solve's scale up to log|X'X|) at one lambda
dense_obj <- function(y, Z, X, lambda) {
  n <- length(y); H <- tcrossprod(Z) + diag(lambda, n); Hi <- solve(H)
  A <- crossprod(X, Hi %*% X); beta <- solve(A, crossprod(X, Hi %*% y))
  r <- y - X %*% beta; rss <- drop(crossprod(r, Hi %*% r))
  list(obj = (n - ncol(X)) * log(rss) + determinant(H)$modulus[[1]] + determinant(A)$modulus[[1]],
       rss = rss, beta = drop(beta), u = drop(crossprod(Z, Hi %*% r)))
}

test_that("matches the dense REML solution (n < m and n > m, with fixed effects)", {
  for (cfg in list(c(12, 30), c(40, 9))) {
    d <- sim_rr(cfg[1], cfg[2], 0.5, 11, nq = 3)
    X <- cbind(1, scale(seq_len(cfg[1])))
    f <- fit_rrblup(d$y, d$Z, X)
    ref <- dense_obj(d$y, d$Z, X, f$lambda)
    expect_equal(f$beta, unname(ref$beta), tolerance = 1e-9)
    expect_equal(unname(f$u), unname(ref$u), tolerance = 1e-8)
    expect_equal(f$Vu, ref$rss / (cfg[1] - 2L), tolerance = 1e-9)
    expect_equal(f$Ve, f$lambda * f$Vu)
    # lambda is the REML optimum: the dense objective does not improve nearby
    o0 <- ref$obj
    for (s in c(0.99, 0.999, 1.001, 1.01)) {
      expect_gte(dense_obj(d$y, d$Z, X, f$lambda * s)$obj, o0 - 1e-9)
    }
  }
})

test_that("matches rrBLUP::mixed.solve() to its optimizer's precision", {
  skip_if_not_installed("rrBLUP")
  chk <- function(y, Z, X = NULL, tol = 5e-6) {
    r <- rrBLUP::mixed.solve(y, Z = Z, X = X)
    f <- fit_rrblup(y, Z, X)
    expect_equal(f$Vu, r$Vu, tolerance = tol)
    expect_equal(f$Ve, r$Ve, tolerance = tol)
    expect_equal(unname(f$beta), as.numeric(r$beta), tolerance = tol)
    expect_lt(max(abs(f$u - as.numeric(r$u))) / max(abs(r$u)), tol)
    # mixed.solve() uses pi = 3.14159 in LL
    expect_equal(f$LL, r$LL, tolerance = 2e-6)
    expect_named(f, c("Vu", "Ve", "beta", "u", "LL", "lambda"))
    invisible(f)
  }
  for (s in 1:3) { d <- sim_rr(100, 300, 0.5, s); chk(d$y, d$Z) }     # n < m
  for (s in 1:2) { d <- sim_rr(300, 80, 0.5, s); chk(d$y, d$Z) }      # n > m
  set.seed(9)
  d <- sim_rr(100, 300, 0.5, 7); X <- cbind(1, rnorm(100), rbinom(100, 1, 0.5))
  chk(d$y + X[, 2], d$Z, X)                                           # fixed effects
  d <- sim_rr(300, 80, 0.5, 7); X <- cbind(1, rnorm(300), rbinom(300, 1, 0.5))
  chk(d$y + X[, 2], d$Z, X)
  d <- sim_rr(100, 300, 0.02, 3); chk(d$y, d$Z)                       # low h2
  d <- sim_rr(100, 300, 0.9, 3);  chk(d$y, d$Z)                       # high h2
  d <- sim_rr(100, 300, 0.5, 4); d$y[5] <- NA; chk(d$y, d$Z)          # NA record
})

test_that("a null signal sits at the delta upper bound like mixed.solve()", {
  skip_if_not_installed("rrBLUP")
  set.seed(1)
  Z <- matrix(rbinom(40 * 30, 2, 0.4) - 0.8, 40, 30); y <- rnorm(40)
  r <- rrBLUP::mixed.solve(y, Z = Z); f <- fit_rrblup(y, Z)
  expect_gt(r$Ve / r$Vu, 1e8)                    # the case exists for this seed
  expect_equal(f$lambda, 1e9)
  expect_equal(f$Ve, r$Ve, tolerance = 1e-4)
  expect_lt(f$Vu, 1e-8 * var(y))
  expect_lt(max(abs(f$u)), 1e-6)
})

test_that("rank-deficient Z (a zero marker) and names are handled", {
  d <- sim_rr(60, 20, 0.5, 5)
  Z0 <- cbind(d$Z, zero = 0)
  f0 <- fit_rrblup(d$y, Z0); f <- fit_rrblup(d$y, d$Z)
  expect_equal(f0$Vu, f$Vu, tolerance = 1e-6)
  expect_equal(unname(f0$u[1:20]), unname(f$u), tolerance = 1e-6)
  expect_equal(f0$u[["zero"]], 0)
  expect_identical(names(f$u), colnames(d$Z))
  expect_identical(names(f$beta), "(Intercept)")
})

test_that("inputs are validated", {
  d <- sim_rr(20, 10, 0.5, 1)
  expect_error(fit_rrblup("a", d$Z), "numeric")
  expect_error(fit_rrblup(d$y[-1], d$Z), "rows")
  expect_error(fit_rrblup(d$y, d$Z, X = cbind(1, rep(1, 20))), "full column rank")
  expect_error(fit_rrblup(d$y, d$Z, X = diag(20)), "more records")
  Zna <- d$Z; Zna[1, 1] <- NA
  expect_error(fit_rrblup(d$y, Zna), "finite")
})

test_that("a large response mean costs no precision (review: shift invariance)", {
  d <- sim_rr(60, 300, 0.3, 1, nq = 5)
  f0 <- fit_rrblup(d$y, d$Z)
  for (s in c(1e5, 1e8)) {
    f <- fit_rrblup(d$y + s, d$Z)
    expect_equal(f$Vu, f0$Vu, tolerance = 1e-5)
    expect_equal(unname(f$u), unname(f0$u), tolerance = 1e-4)
    expect_equal(f$beta, f0$beta + s, tolerance = 1e-9)
  }
  # a covariate-only shift (no constant in X) is not absorbed: results must differ
  X <- cbind(g1 = rep(0:1, 30), g2 = rep(1:0, 30))      # two groups: constant in span(X)
  fa <- fit_rrblup(d$y, d$Z, X); fb <- fit_rrblup(d$y + 1e6, d$Z, X)
  expect_equal(fb$Vu, fa$Vu, tolerance = 1e-5)
  expect_equal(unname(fb$beta), unname(fa$beta) + 1e6, tolerance = 1e-9)
})

test_that(".reml_search finds an interior optimum between the grid end and the bound", {
  s <- .reml_search(function(ld) (ld - 15)^2)           # grid ends at 12, bound at 20
  expect_equal(s$at, "interior")
  expect_equal(s$ld, 15, tolerance = 1e-4)
})

test_that("a multimodal REML profile returns the best basin (review: no-signal boundary)", {
  xi <- c(3.334e-10, 2.963e-9, 9.945e-9, 7.461e-7, .04652, .1754, 2.757, 5.021)
  a <- c(1.137e-10, 6.036e-6, .02072, 2.344e-7, .9762, .000195, .00291, 1.613e-10)
  Q <- qr.Q(qr(matrix(1, 9, 1)), complete = TRUE)
  W <- matrix(1)
  for (i in 1:4) W <- rbind(cbind(W, W), cbind(W, -W))
  Z <- Q %*% diag(sqrt(c(1, xi))) %*% W[1:9, ] / 4
  y <- drop(Q[, -1] %*% sqrt(a))
  f <- fit_rrblup(y, Z)
  expect_lt(f$lambda, 1e-2)                       # the interior basin, not the 1e9 bound
  expect_equal(f$lambda, 0.001041059, tolerance = 1e-4)
  expect_equal(f$Vu, 5.054499, tolerance = 1e-4)
  # (mixed.solve() itself returns the boundary here, so it is no oracle for this case)
})

test_that("a near-constant X column is not mistaken for the intercept (review)", {
  x <- seq(-1, 1, length.out = 8)
  Z <- cbind(x, rep(c(-1, 1), 4)); X <- matrix(1 + 5e-9 * x, 8, 1)
  y <- 1e9 + 3 * x + c(-1, 0, 1, 0, -1, 0, 1, 0)
  f <- fit_rrblup(y, Z, X)
  # exact reparameterization: removing any X b0 from y moves only beta
  g <- fit_rrblup(y - drop(X * 1e9), Z, X)
  expect_equal(f$lambda, g$lambda, tolerance = 1e-6)
  expect_equal(f$u, g$u, tolerance = 1e-6)
  expect_equal(unname(f$beta), unname(g$beta) + 1e9, tolerance = 1e-9)
  skip_if_not_installed("rrBLUP")
  r <- rrBLUP::mixed.solve(y, Z = Z, X = X)
  expect_equal(unname(f$u), as.numeric(r$u), tolerance = 1e-3)
})

test_that("n > m and n <= m branches agree for nearly collinear markers (review: basis accuracy)", {
  set.seed(4)
  Q <- qr.Q(qr(cbind(1, matrix(rnorm(90), 30))))
  e <- 1.8e-7
  Z <- cbind(Q[, 2], Q[, 2] + e * Q[, 3])
  y <- Q[, 2] + 0.001 * Q[, 3]
  a <- fit_rrblup(y, Z)                                  # n > m: smaller Gram is Z'Z
  b <- fit_rrblup(y, cbind(Z, matrix(0, 30, 28)))        # same ZZ', n <= m branch
  # (lambda ~ 1e-8: compare on the log scale, an absolute tolerance would pass anything)
  expect_lt(abs(log(a$lambda / b$lambda)), 1e-3)
  expect_equal(a$Vu, b$Vu, tolerance = 1e-4)
  expect_equal(unname(a$u), unname(b$u[1:2]), tolerance = 1e-3)
})

test_that("a high-heritability optimum near the lower bound is found (review: GREML grid)", {
  set.seed(728)
  for (i in 1:1469) {
    k <- sample(4:16, 1)
    x <- exp(runif(k, -25, 4)); x <- x / mean(x)
    a <- exp(runif(k, -30, 4))
  }
  Q <- qr.Q(qr(matrix(1, k + 1, 1)), complete = TRUE)
  K <- Q %*% diag(c(1, x)) %*% t(Q); K <- K / mean(diag(K))
  y <- drop(scale(Q[, -1] %*% sqrt(a)))
  expect_gt(.greml_h2(matrix(y, 1), K), 0.99)
})

test_that("rank is judged on X, not X'X (review)", {
  set.seed(1)
  Z <- matrix(rnorm(20 * 30), 20); y <- rnorm(20)
  x <- seq(-1, 1, length.out = 20)
  f1 <- fit_rrblup(y, Z, cbind(1, x))
  f2 <- fit_rrblup(y, Z, cbind(1, 1 + 1e-4 * x))    # same column space
  expect_equal(f2$Vu, f1$Vu, tolerance = 1e-6)
  expect_equal(f2$u, f1$u, tolerance = 1e-5)
})

test_that("the fit depends on col(X) only, not its basis (review: conditioning)", {
  set.seed(1)
  Z <- matrix(rnorm(20 * 30), 20); y <- rnorm(20)
  x <- seq(-1, 1, length.out = 20)
  a <- fit_rrblup(y, Z, cbind(1, x))
  b <- fit_rrblup(y, Z, cbind(1, 1 + 1e-4 * x))
  q <- fit_rrblup(y, Z, qr.Q(qr(cbind(1, x))))
  for (f in list(b, q)) {
    expect_equal(f$Vu, a$Vu, tolerance = 1e-6)
    expect_lt(abs(log(f$lambda / a$lambda)), 1e-5)
    expect_equal(f$u, a$u, tolerance = 1e-5)
    expect_equal(f$LL, a$LL, tolerance = 1e-8)
  }
  expect_equal(drop(cbind(1, 1 + 1e-4 * x) %*% b$beta), drop(cbind(1, x) %*% a$beta), tolerance = 1e-6)
})

test_that("markers inside col(X) do not contaminate the fit (review: confounded markers)", {
  n <- 200
  x <- rep(c(-1, 1), 100); z <- rep(c(-1, -1, 1, 1), 50)
  X <- cbind(1, x)
  Q <- qr.Q(qr(cbind(X, z)))
  r <- seq_len(n); r <- drop(r - Q %*% crossprod(Q, r)); r <- r / sqrt(sum(r^2) / (n - 3))
  y <- z + 1e-4 * r
  a <- fit_rrblup(y, matrix(z, n, 1), X)
  b <- fit_rrblup(y, cbind(matrix(x, n, 399), z), X)    # 399 extra columns inside col(X)
  expect_equal(b$Vu, a$Vu, tolerance = 1e-5)
  expect_lt(abs(log(b$lambda / a$lambda)), 1e-4)
  expect_equal(b$LL, a$LL, tolerance = 1e-6)
  expect_equal(unname(b$u[400]), unname(a$u[1]), tolerance = 1e-5)
})

test_that("markers wholly inside col(X) leave Ve = residual variance (review: all-confounded Z)", {
  f <- fit_rrblup(1:3, matrix(1, 3, 3))
  expect_equal(f$Ve, var(1:3), tolerance = 1e-8)
  expect_equal(f$LL, -2.837877066409345, tolerance = 1e-8)
  set.seed(2); y <- rnorm(8)
  g <- fit_rrblup(y, matrix(1, 8, 3))                  # n > m
  expect_equal(g$Ve, var(y), tolerance = 1e-8)
  skip_if_not_installed("rrBLUP")
  expect_equal(f$Ve, rrBLUP::mixed.solve(1:3, Z = matrix(1, 3, 3))$Ve, tolerance = 1e-8)
  expect_equal(g$Ve, rrBLUP::mixed.solve(y, Z = matrix(1, 8, 3))$Ve, tolerance = 1e-6)
})
