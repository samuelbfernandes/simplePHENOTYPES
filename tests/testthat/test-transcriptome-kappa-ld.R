# Covariance-aware kappa estimator (mimic mode). The within-module genetic term must
# be the covariance the generator realizes, so kappa is right when cis and trans
# genetic scores are linked (Codex defect O2). Reference design: one module of T genes,
# shared trans score t, cis scores c_g with cor(c_g, t) = -0.5 and cor(c_g, c_h) = 0.25
# (exact sample correlations from orthonormal columns), h2 = 0.5, omega = 0.2.
# Population: Cov(G_g, G_h) = 0.375 (closed form 0.40), so kappa = (r_w - 0.375) / 0.5.

kappa_design <- function(T_genes, n, seed) {
  set.seed(seed)
  M <- scale(matrix(stats::rnorm(n * (T_genes + 1L)), n, T_genes + 1L), scale = FALSE)
  U <- qr.Q(qr(M))                                  # orthonormal, centred columns
  t_score <- sqrt(n - 1) * U[, 1]                   # unit sample variance
  C <- t(vapply(seq_len(T_genes), function(g) {
    sqrt(n - 1) * (-0.5 * U[, 1] + sqrt(0.75) * U[, g + 1L])
  }, numeric(n)))
  list(t = t_score, C = C)                          # C: T x n, cor(c_g, t) = -0.5
}

test_that("realized within-module genetic term reproduces the O2 population value", {
  T_genes <- 50L; n <- 200L; om <- 0.2; h2 <- 0.5
  d <- kappa_design(T_genes, n, seed = 1)
  sig <- sqrt(1 + 2 * sqrt(om * (1 - om)) * (-0.5))  # sd of sqrt(om) c + sqrt(1 - om) t
  G <- sqrt(h2) * (sqrt(om) * d$C + sqrt(1 - om) * matrix(d$t, T_genes, n, byrow = TRUE)) / sig
  expect_equal(cor(d$C[1, ], d$t), -0.5, tolerance = 1e-10)
  expect_equal(cor(d$C[1, ], d$C[2, ]), 0.25, tolerance = 1e-10)
  tt <- simplePHENOTYPES:::.tx_within_terms(G, rep(h2, T_genes), rep(1L, T_genes), 1L)
  expect_equal(tt$gen, 0.375, tolerance = 1e-10)    # the closed form gives 0.40
  expect_equal(tt$scale, 0.5, tolerance = 1e-10)
  # at the population within-module correlation 0.375 + 0.30 * 0.5 the estimator is 0.30
  expect_equal((0.525 - tt$gen) / tt$scale, 0.30, tolerance = 1e-10)
})

test_that("unlinked genetic scores reduce to the closed form mean(sqrt(h2 (1 - omega)))^2", {
  T_genes <- 40L; n <- 120L; om <- 0.2; h2 <- 0.5
  set.seed(3)
  M <- scale(matrix(stats::rnorm(n * (T_genes + 1L)), n, T_genes + 1L), scale = FALSE)
  U <- qr.Q(qr(M))
  t_score <- sqrt(n - 1) * U[, 1]
  # cis scores orthogonal to t and to each other: rho = gamma = 0, sigma = 1
  C <- t(vapply(seq_len(T_genes), function(g) sqrt(n - 1) * U[, g + 1L], numeric(n)))
  G <- sqrt(h2) * (sqrt(om) * C + sqrt(1 - om) * matrix(t_score, T_genes, n, byrow = TRUE))
  tt <- simplePHENOTYPES:::.tx_within_terms(G, rep(h2, T_genes), rep(1L, T_genes), 1L)
  expect_equal(tt$gen, mean(sqrt(h2 * (1 - om)))^2, tolerance = 1e-10)
  expect_equal(tt$scale, mean(sqrt(1 - h2))^2, tolerance = 1e-10)
})

test_that("kappa is recovered under cis/trans LD at the Es level (downward case)", {
  # Es = G + R with R = sqrt(kappa) m + sqrt(1 - kappa) e (kappa = 0.30). The closed form
  # gives about 0.25 here (the O2 downward bias); the covariance-aware estimate is 0.30.
  T_genes <- 50L; n <- 1000L; om <- 0.2; h2 <- 0.5; kap <- 0.3
  d <- kappa_design(T_genes, n, seed = 2)
  sig <- sqrt(1 + 2 * sqrt(om * (1 - om)) * (-0.5))
  G <- sqrt(h2) * (sqrt(om) * d$C + sqrt(1 - om) * matrix(d$t, T_genes, n, byrow = TRUE)) / sig
  set.seed(1002)
  m <- as.numeric(scale(stats::rnorm(n)))
  E <- t(scale(t(matrix(stats::rnorm(T_genes * n), T_genes, n))))
  R <- sqrt(1 - h2) * (sqrt(kap) * matrix(m, T_genes, n, byrow = TRUE) + sqrt(1 - kap) * E)
  Es <- t(scale(t(G + R)))
  fit <- simplePHENOTYPES:::.tx_kappa_fit(Es, 1L, h2 = rep(h2, T_genes),
                                          Gpre = G, module = rep(1L, T_genes))
  expect_lt(abs(fit$kappa - kap), 0.03)
  closed <- simplePHENOTYPES:::.tx_kappa_fit(Es, 1L, h2 = rep(h2, T_genes), omega = om)
  expect_lt(closed$kappa, kap - 0.03)              # the old estimator is biased down
})

test_that("the O2 reproducer (identical markers, true kappa 0.30) recovers kappa", {
  set.seed(77)
  z <- sample(-1:1, 300, replace = TRUE)
  X <- cbind(m1 = z, m2 = z)
  ann <- data.frame(gene_id = paste0("g", 1:100), chr = 1, tss = 1)
  base <- simulate_transcriptome(X, annotation = ann, cis_window = 0, n_factors = 1,
                                 h2 = 0.5, cis_fraction = 0.2,
                                 residual_module_fraction = 0.3, seed = 4)
  mim <- simulate_transcriptome(X, annotation = ann, cis_window = 0, n_factors = 1,
                                mimic = base$expression, cis_fraction = 0.2, seed = 5)
  expect_lt(abs(mim$reference$kappa - 0.30), 0.05)  # was 0.51 before the fix
  expect_equal(mim$calibration$kappa, mim$reference$kappa)
  # kappa is the reported terms: (r_within - gen_term) / scale_term
  kt <- mim$calibration$kappa_terms
  expect_equal(unname(mim$reference$kappa),
               unname(min(max((kt["r_within"] - kt["gen_term"]) / kt["scale_term"], 0), 1)),
               tolerance = 1e-10)
})

test_that("genes with no realized genetic score are scaled by their realized variance (Codex O1)", {
  # The generator sets G = 0 when a gene has h2 > 0 but no usable cis/trans score, and
  # the mimic rescale then makes the residual the whole expression, so the expression
  # correlation is kappa, not kappa (1 - h2). Exact within-module correlation 0.30.
  T_genes <- 10L; n <- 100L; h2 <- 0.5; kap <- 0.3
  set.seed(11)
  M <- scale(matrix(stats::rnorm(n * (T_genes + 1L)), n, T_genes + 1L), scale = FALSE)
  U <- sqrt(n - 1) * qr.Q(qr(M))                    # orthogonal, unit-variance columns
  Es <- t(sqrt(kap) * U[, 1] + sqrt(1 - kap) * U[, -1])
  G0 <- matrix(0, T_genes, n)
  fit <- simplePHENOTYPES:::.tx_kappa_fit(Es, 1L, h2 = rep(h2, T_genes),
                                          Gpre = G0, module = rep(1L, T_genes))
  expect_equal(fit$r_within, kap, tolerance = 1e-10)
  expect_equal(fit$scale_term, 1, tolerance = 1e-10)
  expect_equal(fit$kappa, kap, tolerance = 1e-10)   # was 0.60 (scale_term 0.5)
  # h2 = 1 with G = 0: no variance at all; terms stay finite and kappa is 0
  fit1 <- simplePHENOTYPES:::.tx_kappa_fit(Es, 1L, h2 = rep(1, T_genes),
                                           Gpre = G0, module = rep(1L, T_genes))
  expect_true(is.finite(fit1$scale_term))
  expect_equal(fit1$kappa, 0)
})

test_that("mixed modules and non-h2 genetic variance are scaled per gene (Codex round 2)", {
  n <- 100L
  set.seed(12)
  M <- scale(matrix(stats::rnorm(n * 2L), n, 2L), scale = FALSE)
  U <- sqrt(n - 1) * qr.Q(qr(M))                    # two orthogonal unit-variance scores
  # four genes, h2 = 0.5: genes 1-2 have G = 0, genes 3-4 Var(G) = 0.5 with cor 0.6.
  # B = 2 * 0.3 / (4 * 3) = 0.05; A = ((2 + 2 sqrt(0.5))^2 - 3) / 12 (old: 0.5 and 0.5)
  G <- rbind(0, 0, sqrt(0.5) * U[, 1], sqrt(0.5) * (0.6 * U[, 1] + 0.8 * U[, 2]))
  tt <- simplePHENOTYPES:::.tx_within_terms(G, rep(0.5, 4), rep(1L, 4), 1L)
  expect_equal(tt$gen, 0.05, tolerance = 1e-10)
  expect_equal(tt$scale, ((2 + 2 * sqrt(0.5))^2 - 3) / 12, tolerance = 1e-10)
  # two genes, h2 = 0.5, Var(G) = 0.125, cor 0.6: total var 0.625, B = 0.075 / 0.625
  G2 <- rbind(sqrt(0.125) * U[, 1], sqrt(0.125) * (0.6 * U[, 1] + 0.8 * U[, 2]))
  t2 <- simplePHENOTYPES:::.tx_within_terms(G2, rep(0.5, 2), rep(1L, 2), 1L)
  expect_equal(t2$gen, 0.12, tolerance = 1e-10)
  expect_equal(t2$scale, 0.8, tolerance = 1e-10)
})
