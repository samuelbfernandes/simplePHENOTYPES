# breedingDesigner SPEC-0035 quick wins: loci-only dosages, vectorised multi-parent
# double_haploid(), sample_parents() storing the trait, vectorised founder keys.

perf_pop <- function(n = 30) {
  data("SNP55K_maize282_maf04", envir = environment())
  as_population(SNP55K_maize282_maf04, individuals = seq_len(n))
}

test_that("dosages(loci =) is the row subset of the full matrix (index, name, repeat)", {
  pop <- perf_pop()
  full <- dosages(pop)
  expect_identical(dosages(pop, loci = c(9, 1, 5)), full[c(9, 1, 5), , drop = FALSE])
  nm <- pop$map$snp[c(5, 2)]
  expect_identical(dosages(pop, loci = nm), full[nm, , drop = FALSE])
  expect_identical(dosages(pop, loci = c(3, 3)), full[c(3, 3), , drop = FALSE])
  expect_error(dosages(pop, loci = 0), "whole-number marker")
  expect_error(dosages(pop, loci = nrow(pop$map) + 1), "whole-number marker")
  expect_error(dosages(pop, loci = "nope"), "not found")
})

test_that("additive/genotypic/gxe/phenotype values equal the full-matrix scores exactly", {
  pop <- perf_pop()
  q <- c(9, 1, 5)
  a <- c(0.5, -1, 2)
  b <- c(0.2, -0.1, 0.3)
  z <- dosages(pop)[q, , drop = FALSE]
  expect_identical(additive_value(pop, q, a),
                   stats::setNames(as.numeric(colSums(z * a)), pop$ids))
  expect_identical(gxe_value(pop, q, b, 0.7),
                   stats::setNames(as.numeric(colSums(z * b) + 0.7), pop$ids))
  expect_identical(genotypic_value(pop, q, a, c(0.1, 0.2, 0.3)),
                   stats::setNames(as.numeric(colSums(z * a + (z == 0) * c(0.1, 0.2, 0.3))),
                                   pop$ids))
  y <- phenotype_value(pop, q, a, var_e = 0.5, gxe = b, env = 0.3, seed = 4)
  set.seed(4)
  e <- rnorm(n_individuals(pop), sd = sqrt(0.5))
  expect_identical(as.numeric(y),
                   as.numeric(colSums(z * a) + e + colSums(z * b) * qnorm(0.3)))
  # a dosage matrix and a subset phenotype_sim take the same path
  expect_identical(additive_value(dosages(pop), q, a), additive_value(pop, q, a))
})

test_that("the loci-only scorers never build the full dosage matrix", {
  pop <- perf_pop()
  full_rows <- nrow(pop$map)
  seen <- integer()
  dosages_orig <- dosages
  testthat::local_mocked_bindings(
    dosages = function(x, loci = NULL) {
      seen <<- c(seen, if (is.null(loci)) full_rows else length(loci))
      dosages_orig(x, loci)
    }
  )
  phenotype_value(pop, c(1, 5, 9), c(1, 1, 1), var_e = 1, gxe = c(1, 1, 1),
                  env = 0.5, seed = 1)
  expect_identical(seen, 3L)   # one pass, three rows, no full matrix
})

# ---- double_haploid() on many parents -------------------------------------------

test_that("double_haploid(pop, n) equals looping single parents under one seed, draw for draw", {
  pop <- perf_pop(6)
  f1 <- cross(pop[1], pop[2], n = 4, seed = 11)   # heterozygous parents with a pedigree
  for (itf in list(NULL, "poisson")) {
    set.seed(5)
    ref <- do.call(c, lapply(seq_len(n_individuals(f1)), function(i) {
      double_haploid(f1[i], n = 3, interference = itf)
    }))
    ref_state <- .Random.seed
    set.seed(5)
    new <- double_haploid(f1, n = 3, interference = itf)
    expect_identical(.Random.seed, ref_state)            # same stream consumed
    expect_identical(unname(new$cis), unname(ref$cis))
    expect_identical(unname(new$trans), unname(ref$trans))
    expect_identical(new$keys, ref$keys)                 # same pedigree identity
    expect_identical(parentage(new)[, setdiff(names(parentage(new)), "id")],
                     parentage(ref)[, setdiff(names(parentage(ref)), "id")])
    expect_identical(dim(new$cis), c(nrow(pop$map), 3L * n_individuals(f1)))
    expect_false(any(dosages(new) == 0))                 # fully homozygous
    expect_false(anyDuplicated(new$ids) > 0)
  }
  # seeded call restores the caller's stream and is reproducible
  expect_identical(double_haploid(f1, n = 2, seed = 3)$cis,
                   double_haploid(f1, n = 2, seed = 3)$cis)
  # a single individual keeps its own path and ids
  one <- double_haploid(f1[2], n = 2, seed = 4)
  expect_identical(one$ids, c("dh_1", "dh_2"))
  expect_identical(one$origin, paste0("double_haploid(", f1$ids[2], ")"))
  expect_error(double_haploid(f1, n = 0), "positive")
  expect_error(double_haploid(f1, interference = 3), "double_haploid\\(\\)")
})

# ---- sample_parents() stores the trait (DECISION-048) ---------------------------

test_that("ph -> OCS -> sample_parents -> DH -> ph2 reuses the trait (no refit)", {
  pop <- perf_pop(10)
  f2 <- selfcross(cross(pop[1], pop[2], n = 1, seed = 1), n = 60, seed = 9)
  ph <- simulate_phenotype(f2, h2 = 0.5, seed = 7) |> additive(n_qtn = 30)
  oc <- optimum_contribution(ph, merit = "bv", lambda = 5)
  par <- sample_parents(oc, f2, n = 8, seed = 4)
  # the parents carry exactly what select_ind() would have stored
  expect_identical(population_trait(par), population_trait(select_ind(ph, prop = 0.25)))
  expect_equal(population_trait(par)$h2, 0.5)
  dh <- double_haploid(par, n = 15, seed = 5)
  expect_identical(dh$trait, par$trait)                      # the DH keep it
  ph2 <- expect_no_warning(simulate_phenotype(dh, seed = 6))  # no h2, no refit
  expect_true(isTRUE(ph2$frozen))
  expect_equal(ph2$trait$var_e, 0.5)             # V_E held from the base
  # OCS on a phenotype with no storable trait clears it, as select_ind() does
  ph_v <- simulate_phenotype(f2, h2 = 0.5, seed = 7) |>
    additive(prop = 0.4, n_qtn = 10) |> vqtl(prop = 0.1)
  par_e <- sample_parents(optimum_contribution(ph_v, merit = "bv", lambda = 5),
                          f2, n = 8, seed = 4)
  expect_null(par_e$trait)
  # review F1: merit from replication 2 of a vary_qtn simulation is not replication
  # 1's architecture, so the parents must not carry (and later reuse) rep 1's trait
  ph_r <- simulate_phenotype(f2, h2 = 0.5, n_reps = 2, vary_qtn = TRUE, seed = 17) |>
    additive(n_qtn = 5)
  expect_null(sample_parents(optimum_contribution(ph_r, rep = 2, lambda = 0), f2,
                             n = 8, seed = 3)$trait)
  expect_false(is.null(sample_parents(optimum_contribution(ph_r, rep = 1, lambda = 0),
                                      f2, n = 8, seed = 3)$trait))
  ph_f <- simulate_phenotype(f2, h2 = 0.5, n_reps = 2, seed = 17) |> additive(n_qtn = 5)
  expect_false(is.null(sample_parents(optimum_contribution(ph_f, rep = 2, lambda = 0),
                                      f2, n = 8, seed = 3)$trait))
  # an ocs from a numeric merit (no phenotype) leaves the population's trait alone
  oc_num <- optimum_contribution(f2, merit = stats::setNames(rnorm(60), f2$ids), lambda = 5)
  expect_false("trait" %in% names(oc_num))
  expect_null(sample_parents(oc_num, f2, n = 8, seed = 4)$trait)
})

# ---- founder-key hashing (Rust, column-wise) ------------------------------------

test_that("founder keys keep their meaning: .stable_key of id and the strand texts", {
  set.seed(2)
  m <- 37L
  cis <- matrix(rbinom(m * 5, 1, 0.5), m, 5)
  trans <- matrix(rbinom(m * 5, 1, 0.5), m, 5)
  cis[, 2] <- cis[, 1]; trans[, 2] <- trans[, 1]        # same haplotypes, other id
  ids <- c("a", "b", "c", "é", "e")
  storage.mode(cis) <- storage.mode(trans) <- "integer"
  ref <- function(pool) vapply(seq_along(ids), function(j) {
    paste0("f", simplePHENOTYPES:::.stable_key(
      "founder", pool, ids[j], paste(cis[, j], collapse = ""),
      paste(trans[, j], collapse = "")))
  }, character(1))
  for (pool in list("A", NA_character_)) {
    fp <- simplePHENOTYPES:::.founder_pedigree(ids, cis, trans, pool)
    expect_identical(fp$keys, ref(pool))
  }
  # identical haplotypes + identical id + pool -> identical key; any change -> new key
  k <- simplePHENOTYPES:::.founder_pedigree(c("x", "x", "y"), cis[, c(1, 2, 1)],
                                            trans[, c(1, 2, 1)], "A")$keys
  expect_identical(k[1], k[2])
  expect_false(k[1] == k[3])
  trans2 <- trans; trans2[5, 1] <- 1L - trans2[5, 1]
  expect_false(simplePHENOTYPES:::.founder_pedigree("a", cis[, 1, drop = FALSE],
    trans2[, 1, drop = FALSE], "A")$keys == ref("A")[1])
  # values above 9 (not a Population's haplotypes) take the generic text path
  big <- cis; big[1, 1] <- 12L
  expect_identical(
    simplePHENOTYPES:::.founder_pedigree(ids, big, trans, "A")$keys[1],
    paste0("f", simplePHENOTYPES:::.stable_key("founder", "A", "a",
           paste(big[, 1], collapse = ""), paste(trans[, 1], collapse = ""))))
  # a real Population: its keys are those of its haplotypes
  pop <- perf_pop(6)
  expect_identical(pop$keys, simplePHENOTYPES:::.founder_pedigree(
    pop$ids, pop$cis, pop$trans, NA_character_)$keys)
})
