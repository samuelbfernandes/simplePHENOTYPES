# Mimic mode for simulate_transcriptome(): calibrate the generator to a user
# expression matrix (per-gene moments, the co-expression factor count and
# module strength kappa, and -- when genotypes are paired -- a per-gene GREML
# heritability *distribution*), then GENERATE new synthetic expression with
# those calibrated parameters. Mimic calibrates the expression generator only:
# it does NOT retain the reference matrix's loadings/signs (every generated gene
# loads +1 on one factor), and eQTL effects and phenotype slopes stay de novo
# (SPEC-transcriptome.md Section 5).

# Documented minimum sample sizes (see simulate_transcriptome()): below
# .TX_MIN_N_STABLE individuals the finite-sample G-R covariance makes the realized
# heritability `h2_realized` = Var(G)/Var(P) unreliable (a warning is issued); below
# .TX_MIN_N_GREML individuals mimic's per-gene GREML estimates are noise.
.TX_MIN_N_STABLE <- 30L
.TX_MIN_N_GREML  <- 100L

#' Genomic relationship matrix from reference-centered dosages
#'
#' `K = Z Z' / m` on the reference-centered dosages `Z` (individuals x markers),
#' then normalized to a mean diagonal of 1 so a variance-component ratio maps
#' directly to heritability. Pure R; used only by the GREML calibrator.
#' @keywords internal
#' @noRd
.tx_grm <- function(Z) {
  m <- ncol(Z)
  K <- tcrossprod(Z) / m                       # n x n
  d <- mean(diag(K))
  if (is.finite(d) && d > 0) K <- K / d
  K
}

#' Per-gene GREML heritability (EMMA-style single-component REML)
#'
#' For each gene `y` (a row of `Y`) fits `y = 1 mu + u + e`, `u ~ N(0, sigma_g^2 K)`,
#' `e ~ N(0, sigma_e^2 I)`, and returns `h2 = sigma_g^2 / (sigma_g^2 + sigma_e^2)`.
#' One eigendecomposition of `K` is shared across genes; each gene is a 1-D REML
#' optimization over `delta = sigma_e^2 / sigma_g^2` (Kang et al. 2008, EMMA). The
#' GRM has mean diagonal 1, so `h2 = 1 / (1 + delta_hat)`. This calibrates the
#' target `h2` distribution; it does not fit individual eQTL effects.
#'
#' Model reference: Kang et al. (2008) Genetics 178(3):1709-1723,
#' doi:10.1534/genetics.107.080101 (EMMA; page/equation numbers not verified).
#' Identifiability is governed by the spectrum of `K` on the subspace orthogonal to
#' the intercept (the fixed effect `1 mu`), i.e. the eigenvalues of the projected
#' matrix `P K P`, `P = I - 11'/n`, not the raw spectrum of `K`. When those `n - 1`
#' eigenvalues are all equal -- e.g. `K = 0`, `K = I`, or any `K = a (I - 11'/n) +
#' b 11'` (such as a centred GRM from a balanced marker set) -- the REML profile is
#' analytically constant and `h2` is not identifiable; every gene then gets
#' `h2 = 0` and the result carries `attr(, "identifiable") = FALSE` (never
#' optimizer noise); otherwise the plain numeric vector is returned.
#' @keywords internal
#' @noRd
.greml_h2 <- function(Y, K) {
  n <- ncol(Y)
  if (nrow(K) != n || ncol(K) != n) {
    stop(".greml_h2(): K must be n_individuals square.", call. = FALSE)
  }
  eig <- eigen(K, symmetric = TRUE)
  xi <- pmax(eig$values, 0)                     # clamp tiny negative eigenvalues
  # spectrum of K on the complement of the intercept: orthonormal basis Qc of
  # 1-perp (columns 2..n of the QR of 1), then the eigenvalues of Qc' K Qc
  Qc <- qr.Q(qr(matrix(1, n, 1L)), complete = TRUE)[, -1L, drop = FALSE]
  xp <- pmax(eigen(crossprod(Qc, K %*% Qc), symmetric = TRUE,
                   only.values = TRUE)$values, 0)
  if (length(xp) < 2L || max(xp) - min(xp) <= 1e-8 * max(1, max(xp))) {
    return(structure(rep(0, nrow(Y)), identifiable = FALSE))
  }
  U  <- eig$vectors
  omega <- as.numeric(crossprod(U, rep(1, n)))  # U' 1 (intercept in rotated space)
  h2 <- numeric(nrow(Y))
  for (g in seq_len(nrow(Y))) {
    y <- Y[g, ]
    # absolute cutoff is intentional: the sole public caller standardizes every row to unit sd first, so this only catches degenerate/non-finite rows
    if (!is.finite(stats::sd(y)) || stats::sd(y) < 1e-12) { h2[g] <- 0; next }
    eta <- as.numeric(crossprod(U, y))          # U' y
    negll <- function(ld) {                     # ld = log(delta); minimize -REML
      d <- exp(ld); w <- 1 / (xi + d)
      A <- sum(w * omega^2)
      b <- sum(w * omega * eta)
      cc <- sum(w * eta^2)
      rss <- cc - b^2 / A                        # GLS residual sum of squares
      if (!is.finite(rss) || rss <= 0 || !is.finite(A) || A <= 0) return(1e10)
      0.5 * ((n - 1) * log(rss) + sum(log(xi + d)) + log(A))
    }
    s <- .reml_search(negll)
    # delta -> 0 is h2 = 1, delta -> Inf is h2 = 0
    h2[g] <- if (s$at == "lower") 1 else if (s$at == "upper") 0 else
      min(max(1 / (1 + exp(s$ld)), 0), 1)
    if (!is.finite(h2[g])) h2[g] <- 0
  }
  h2
}

#' One-dimensional REML search over log(delta), `delta = sigma_e^2 / sigma_g^2`
#'
#' Shared by `.greml_h2()` and `fit_rrblup()`. A wide bracket can start
#' `optimize()` poorly (the profile is not guaranteed to be unimodal in delta), so
#' it brackets `optimize()` around a grid minimum and compares the result against
#' both boundaries. `negll(ld)` is the (negative) REML objective at `ld`. Returns
#' the minimizing `ld` and where it lies: `at` is `"interior"`, `"lower"` or
#' `"upper"` (a boundary, where `ld` is the bound).
#' @keywords internal
#' @noRd
.reml_search <- function(negll, grid = seq(-20, 20, length.out = 41),
                         bounds = c(-20, 20), tol = .Machine$double.eps^0.25) {
  gv <- vapply(grid, negll, numeric(1))
  # the profile need not be unimodal: refine every grid local minimum (a grid end
  # brackets to its bound) and keep the best
  ng <- length(grid)
  loc <- which(gv <= c(Inf, gv[-ng]) & gv <= c(gv[-1L], Inf))
  opts <- lapply(loc, function(j) {
    lo <- if (j == 1L) bounds[1] else grid[j - 1L]
    hi <- if (j == ng) bounds[2] else grid[j + 1L]
    stats::optimize(negll, c(lo, hi), tol = tol)
  })
  opt <- opts[[which.min(vapply(opts, function(o) o$objective, numeric(1)))]]
  cand <- c(opt$objective, negll(bounds[1]), negll(bounds[2]))
  best <- which.min(cand)
  list(ld = if (best == 1L) opt$minimum else bounds[best - 1L],
       at = c("interior", "lower", "upper")[best], objective = cand[best])
}

#' Number of co-expression factors by a Marchenko-Pastur edge
#'
#' Counts the eigenvalues of the individual covariance of standardized expression
#' `(1/T) Es' Es` that exceed the Marchenko-Pastur upper edge `(1 + sqrt(n/T))^2`
#' expected under pure noise -- a standard signal-factor count. Capped to the
#' generator's factor range.
#' @keywords internal
#' @noRd
.tx_estimate_factors <- function(Es) {
  Tg <- nrow(Es); n <- ncol(Es)
  if (Tg < 2L || n < 3L) return(1L)
  C  <- crossprod(Es) / Tg                       # n x n
  ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
  lambda_plus <- (1 + sqrt(n / Tg))^2            # noise upper edge (unit-variance rows)
  q <- sum(ev > lambda_plus)
  as.integer(min(max(q, 1L), min(50L, n - 2L)))
}

#' Co-expression strength (residual module fraction) from a spiked-covariance fit
#'
#' Estimates the generator's residual module fraction `kappa` from standardized
#' expression `Es` (genes x individuals) WITHOUT double counting genetic trans
#' structure and without turning pure noise into structure.
#'
#' 1. `r_w`, the mean within-module correlation of the OBSERVED expression. For
#'    `Q = 1` it is the mean correlation over all gene pairs (no module membership
#'    is needed). For `Q > 1` the input's module membership is unknown, so the
#'    leading `Q` eigenvalues `lambda_i` of the gene-gene correlation matrix are
#'    inverted through the Baik-Ben Arous-Peche spiked-model relation
#'    `lambda = ell (1 + y / (ell - 1))`, `y = T / n`, to spike sizes
#'    `s_i = ell_i - 1`; eigenvalues at or below the Marchenko-Pastur edge
#'    `(1 + sqrt(y))^2` are noise and contribute 0; `r_w = sum(s_i) / (T - Q)`.
#'    This assumes the leading spikes are the equal-size module factors, so for
#'    `Q > 1` strong cis/trans LD in the input can bias `r_w`.
#' 2. The generator's expression is `Y_g = G_g + R_g` (unit variance), with
#'    `G_g = sqrt(h2_g) (sqrt(om_g) c_g + sqrt(1 - om_g) t_q) / sigma_g`,
#'    `sigma_g^2 = 1 + 2 sqrt(om_g (1 - om_g)) rho_g`, `rho_g = Cov(c_g, t_q)`,
#'    and `R_g = sqrt(1 - h2_g) (sqrt(kappa) m_q + sqrt(1 - kappa) e_g)`. Here `c_g`
#'    is the cis score, `t_q` the trans score of module `q`, `m_q` the shared
#'    residual module factor and `e_g` the gene noise, all unit variance. For genes
#'    `g != h` in one module `q`:
#'    `Cov(Y_g, Y_h) = Cov(G_g, G_h) + kappa sqrt((1 - h2_g)(1 - h2_h))` with
#'    `Cov(G_g, G_h) = sqrt(h2_g h2_h) [sqrt(om_g om_h) gamma_gh + sqrt(om_g (1 - om_h)) rho_g
#'    + sqrt((1 - om_g) om_h) rho_h + sqrt((1 - om_g)(1 - om_h))] / (sigma_g sigma_h)`,
#'    where `gamma_gh = Cov(c_g, c_h)`.
#' 3. Averaging over the in-module pairs with the weights that give `r_w`:
#'    `r_w = kappa A + B`, with `A = sum_q sum_{g != h in q} sqrt((1 - h2_g)(1 - h2_h)) / (n_q (T - Q))`
#'    and `B` the same sum over `Cov(G_g, G_h)`. So `kappa = (r_w - B) / A`, clamped
#'    to `[0, 1]`.
#'
#' Unlinked reduction: with no cis/trans LD (`gamma = rho = 0`, so `sigma = 1`) and
#' no cis-cis LD, `Cov(G_g, G_h) = sqrt(h2_g (1 - om_g) h2_h (1 - om_h))`. For
#' homogeneous genes `B = mean(sqrt(h2 (1 - omega)))^2` and
#' `A = mean(sqrt(1 - h2))^2`: the closed form, used when `Gpre` is `NULL`.
#'
#' In mimic mode `gamma` and `rho` are properties of the cis/trans draws, not of
#' the per-gene targets, so `B` is computed from the genetic scores the generator
#' REALIZES (`Gpre`, one row per gene, unit-scale and before the mimic rescale).
#' Those are the sample analogue of `Cov(G_g, G_h)`, so `B` is the realized term.
#'
#' Heuristic guard (not a standard error): with `Gpre`, when the residual share `A`
#' is below `2 sqrt(2 / n) / T`, the sampling noise of the realized term (the rule
#' of thumb for independent noise, `sqrt(2 / n) / T`, doubled) is of the same order as `A`, so `kappa` is
#' set to 0. The terms are still reported. Upgrade: a standard error for `kappa`.
#'
#' Assumptions: modules of about equal size (the spiked inversion), cross-module
#' covariance is zero (the spiked model has no other structure), the per-gene `h2`
#' are the generator's targets, and independent individuals. The formula is this
#' package's own estimator (the spiked-model inversion is a standard random-matrix
#' result; no page-level source is claimed).
#' @keywords internal
#' @noRd
.tx_kappa_fit <- function(Es, Q, h2 = 0, omega = 0.25, Gpre = NULL, module = NULL) {
  Tg <- nrow(Es); n <- ncol(Es)
  none <- list(kappa = 0, r_within = 0, gen_term = 0, scale_term = 0)
  if (Tg < 2L || n < 3L || Tg - Q <= 0) return(none)
  if (is.null(module)) module <- rep(1L, Tg)    # one module (the Q = 1 case)
  r_w <- if (Q == 1L) .tx_within_corr(Es, module, Q) else .tx_spectral_r(Es, Q)
  h2 <- pmin(pmax(as.numeric(h2), 0), 1)
  terms <- if (is.null(Gpre)) {
    list(gen = mean(sqrt(h2 * (1 - as.numeric(omega))))^2, scale = mean(sqrt(1 - h2))^2)
  } else {
    .tx_within_terms(Gpre, h2, module, Q)
  }
  # shortcut: with a tiny residual share (h2 near 1) the realized genetic term is
  # sampling noise and kappa is not identified, so kappa = 0 (it manufactured kappa = 1
  # on a 5-gene noise input). Upgrade: a standard error for kappa.
  # shortcut: with `Gpre` the realized term carries sampling noise about sqrt(2/n)/T,
  # so a residual share A below 2 sqrt(2/n)/T is a heuristic guard: kappa = 0.
  # Upgrade: a standard error for kappa.
  floor_scale <- if (is.null(Gpre)) 1e-8 else 2 * sqrt(2 / n) / Tg
  if (!is.finite(terms$scale) || terms$scale <= floor_scale)
    return(list(kappa = 0, r_within = r_w, gen_term = terms$gen, scale_term = terms$scale))
  kappa <- min(max((r_w - terms$gen) / terms$scale, 0), 1)
  list(kappa = kappa, r_within = r_w, gen_term = terms$gen, scale_term = terms$scale)
}

#' Kappa only (see `.tx_kappa_fit()`)
#' @noRd
.tx_estimate_kappa <- function(Es, Q, h2 = 0, omega = 0.25, Gpre = NULL, module = NULL) {
  .tx_kappa_fit(Es, Q, h2 = h2, omega = omega, Gpre = Gpre, module = module)$kappa
}

#' Within-module terms of the covariance-aware kappa estimator
#'
#' `B = sum_q sum_{g != h in q} Cov(G_g, G_h) / (n_q (T - Q))` and
#' `A = sum_q sum_{g != h in q} sqrt((1 - h2_g)(1 - h2_h)) / (n_q (T - Q))`, from
#' the realized genetic scores `Gpre` (T x n, one row per gene). Per-module sums give
#' the pair sums without forming a T x T matrix: for module q with centred rows
#' `G_g`, `sum_{g != h} C_gh = ||sum_g G_g||^2 / (n - 1) - sum_g Var(G_g)`.
#' @keywords internal
#' @noRd
.tx_spectral_r <- function(Es, Q) {
  Tg <- nrow(Es); n <- ncol(Es)
  C  <- crossprod(Es) / Tg                       # n x n; same nonzero spectrum
  ev <- sort(eigen(C, symmetric = TRUE, only.values = TRUE)$values,
             decreasing = TRUE)
  lam <- ev * Tg / (n - 1)                       # T x T correlation eigenvalues
  y <- Tg / n
  edge <- (1 + sqrt(y))^2
  lam <- lam[seq_len(min(Q, length(lam)))]
  s <- vapply(lam, function(l) {
    if (!is.finite(l) || l <= edge) return(0)
    b <- l + 1 - y
    ell <- (b + sqrt(max(b^2 - 4 * l, 0))) / 2
    max(ell - 1, 0)
  }, numeric(1))
  sum(s) / (Tg - Q)
}

# Q = 1: the within-module mean correlation is the mean over all gene pairs, with no
# module membership needed (the input's modules are unknown).
.tx_within_corr <- function(Es, module, Q) {
  Tg <- nrow(Es)
  nrm <- sqrt(rowSums(Es^2))
  E2 <- Es / ifelse(nrm > 0, nrm, 1)              # unit-norm rows: R = E2 E2'
  mod <- as.integer(module)
  nq <- tabulate(mod, nbins = max(mod))[sort(unique(mod))]
  S <- rowsum(E2, mod)
  diag_q <- rowsum(rowSums(E2^2), mod)[, 1]       # self-pairs, removed below
  sum((rowSums(S^2) - diag_q) / nq) / (Tg - Q)
}

.tx_within_terms <- function(Gpre, h2, module, Q) {
  Tg <- nrow(Gpre); n <- ncol(Gpre)
  Gc <- Gpre - rowMeans(Gpre)                    # centre each gene's realized score
  v  <- rowSums(Gc^2) / (n - 1)                  # realized Var(G_g)
  # correlation units: divide by the realized total sd sqrt(Var(G_g) + 1 - h2_g). It is
  # 1 when Var(G_g) = h2_g; a gene with G = 0 is all residual after the mimic rescale
  # (Codex O1). A gene with no variance at all keeps 1 (its terms are 0).
  s  <- sqrt(v + 1 - h2)
  s[!(s > 0)] <- 1
  Gc <- Gc / s
  v  <- v / s^2
  a  <- sqrt(1 - h2) / s
  mod <- as.integer(module)
  nq  <- tabulate(mod, nbins = max(mod))[sort(unique(mod))]
  Ssum <- rowsum(Gc, mod)                        # per-module sums, sorted module order
  cov_in <- rowSums(Ssum^2) / (n - 1) - rowsum(v, mod)[, 1]
  scale_in <- rowsum(a, mod)[, 1]^2 - rowsum(a^2, mod)[, 1]
  denom <- Tg - Q
  list(gen = sum(cov_in / nq) / denom, scale = sum(scale_in / nq) / denom)
}

#' Calibrate the generator to a user expression matrix (mimic mode)
#'
#' Estimates, from `mimic` (genes x individuals) aligned to the reference
#' individuals: exact per-gene mean `mu` and variance `V`; a per-gene GREML
#' heritability `h2` (REML on the GRM of `Z`); the co-expression factor count `Q`
#' (Marchenko-Pastur). It also returns the standardized matrix `Es` so the caller
#' can compute the co-expression strength `kappa` against the FINAL factor count
#' (which a user `n_factors` may override). These calibrate the *generator's
#' targets*; eQTL effects, loadings (and their signs), and phenotype slopes
#' remain de novo. The per-gene GREML values are a DISTRIBUTION-level
#' calibration: for sparse eQTL architectures they do not correspond to the
#' truth gene by gene (the estimate is noisy, with sd about 0.1 at n = 280).
#' @keywords internal
#' @noRd
.tx_mimic_calibrate <- function(mimic, sim, Z) {
  if (!is.matrix(mimic) || !is.numeric(mimic)) {
    stop("simulate_transcriptome(): `mimic` must be a numeric genes-by-",
         "individuals matrix.", call. = FALSE)
  }
  if (nrow(mimic) < 1L) {
    stop("simulate_transcriptome(): `mimic` has no genes.", call. = FALSE)
  }
  if (any(!is.finite(mimic))) {
    stop("simulate_transcriptome(): `mimic` has non-finite values; impute or ",
         "remove them first.", call. = FALSE)
  }
  cn <- colnames(mimic)
  if (is.null(cn)) {
    if (ncol(mimic) != sim$n_ind) {
      stop("simulate_transcriptome(): `mimic` has no individual (column) names ",
           "and its ", ncol(mimic), " columns do not match the ", sim$n_ind,
           " individuals; name its columns or match the order.", call. = FALSE)
    }
    E <- mimic
    colnames(E) <- sim$ids
  } else {
    if (anyDuplicated(cn)) {
      stop("simulate_transcriptome(): `mimic` has duplicate individual (column) ",
           "names.", call. = FALSE)
    }
    m <- match(sim$ids, cn)
    if (anyNA(m)) {
      stop("simulate_transcriptome(): `mimic` is missing individual(s): ",
           paste(utils::head(sim$ids[is.na(m)], 5), collapse = ", "), ".",
           call. = FALSE)
    }
    E <- mimic[, m, drop = FALSE]
  }
  # Gene ids key the returned truth tables (cis_eqtl/loadings), so present names
  # must be unique and non-empty; absent names (NULL rownames) are auto-assigned,
  # matching how simulate_phenotype(expression=) handles gene labels.
  gene_ids <- rownames(E)
  if (is.null(gene_ids)) {
    gene_ids <- paste0("gene", seq_len(nrow(E)))
  } else if (anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(gene_ids)) {
    stop("simulate_transcriptome(): `mimic` has empty, NA, or duplicate gene ",
         "(row) names; give unique names or omit row names to auto-assign them.",
         call. = FALSE)
  }
  mu <- rowMeans(E)
  V  <- apply(E, 1L, stats::var)
  Es <- t(apply(E, 1L, function(r) {
    s <- stats::sd(r); if (is.finite(s) && s > 0) (r - mean(r)) / s else rep(0, length(r))
  }))
  if (sim$n_ind < .TX_MIN_N_GREML) {
    warning("simulate_transcriptome(): `mimic` calibrates per-gene heritability ",
            "by GREML on only ", sim$n_ind, " individuals (< ", .TX_MIN_N_GREML,
            "). Per-gene GREML estimates are then mostly sampling noise: treat ",
            "`calibration$h2` as a distribution-level calibration, not a ",
            "gene-by-gene estimate (with n = 280 the per-gene sd is already ",
            "about 0.1).", call. = FALSE)
  }
  K  <- .tx_grm(Z)
  h2r <- .greml_h2(Es, K)
  if (identical(attr(h2r, "identifiable"), FALSE)) {
    warning("simulate_transcriptome(): the genomic relationship matrix has no ",
            "variation across individuals once the intercept is projected out, ",
            "so per-gene GREML heritability is not identifiable; `mimic` sets ",
            "calibration$h2 to 0 for every gene.", call. = FALSE)
  }
  h2 <- as.numeric(h2r)
  Q  <- .tx_estimate_factors(Es)          # Marchenko-Pastur factor count
  list(E = E, mu = mu, V = V, h2 = h2, Q = Q, Es = Es,
       T_genes = nrow(E), gene_ids = gene_ids)
}
