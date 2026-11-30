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
