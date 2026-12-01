# dosages(pop, loci =) and the single-pass scorers (TODO Program 4, item 1):
# additive_value(), genotypic_value(), gxe_value() and phenotype_value() expand
# only the requested loci, and return exactly what the dense-matrix code did.

loci_pop <- function() {
  data("SNP55K_maize282_maf04", envir = environment())
  as_population(SNP55K_maize282_maf04, individuals = 1:25)
}
# the old code path: the whole dense dosage matrix, then index
dense_of <- function(pop) {
  d <- pop$cis + pop$trans - 1L
  dimnames(d) <- list(pop$map$snp, pop$ids)
  d
}
lq <- c(9, 1, 40, 5, 5)                    # unsorted, with a repeat
la <- c(0.5, -1, 2, 0.3, -0.7)
lb <- c(0.2, -0.1, 0.3, 0.4, 0.1)
ld <- c(0, 1, 0.5, 0, 2)

test_that("dosages(loci =) is the same rows of the full matrix", {
  pop <- loci_pop()
  full <- dense_of(pop)
  expect_identical(dosages(pop), full)
  expect_identical(dosages(pop, loci = lq), full[lq, , drop = FALSE])
  nm <- pop$map$snp[lq]
  expect_identical(dosages(pop, loci = nm), full[lq, , drop = FALSE])
  expect_identical(dosages(pop, loci = 7), full[7, , drop = FALSE])
  expect_identical(dim(dosages(pop, loci = lq)), c(length(lq), n_individuals(pop)))
  expect_error(dosages(pop, loci = 0), "dosages\\(\\): numeric `loci`")
  expect_error(dosages(pop, loci = nrow(full) + 1), "1\\.\\.")
  expect_error(dosages(pop, loci = "no_such_marker"), "not found")
  expect_error(dosages(pop, loci = integer(0)), "at least one locus")
})

test_that("scorers equal the dense-matrix computation exactly", {
  pop <- loci_pop()
  z <- dense_of(pop)[lq, , drop = FALSE]
  expect_identical(additive_value(pop, lq, la),
                   setNames(as.numeric(colSums(z * la)), pop$ids))
  expect_identical(additive_value(pop, pop$map$snp[lq], la),
                   additive_value(pop, lq, la))
  expect_identical(gxe_value(pop, lq, lb, intercept = 0.7),
                   setNames(as.numeric(colSums(z * lb) + 0.7), pop$ids))
  expect_identical(genotypic_value(pop, lq, la, ld),
                   setNames(as.numeric(colSums(z * la + (z == 0) * ld)), pop$ids))
  # a plain dosage matrix and a subset phenotype_sim give the same values
  expect_identical(additive_value(dense_of(pop), lq, la),
                   additive_value(pop, lq, la))
})

test_that("phenotype_value equals the old two-pass pipeline (value and stream)", {
  pop <- loci_pop()
  z <- dense_of(pop)[lq, , drop = FALSE]
  g <- colSums(z * la)
  s <- colSums(z * lb) + 0.3
  ve <- 0.8
  n <- ncol(z)
  # additive only: g + e with e = rnorm(n, 0, sqrt(ve)) from the seeded stream
  set.seed(11)
  y0 <- g + stats::rnorm(n, 0, sqrt(ve))
  expect_equal(as.numeric(phenotype_value(pop, lq, la, var_e = ve, seed = 11)),
               as.numeric(y0), tolerance = 0)
  # G x E: runif(1) (env) is drawn before the residual, w = qnorm(env, sd)
  set.seed(12)
  p <- stats::runif(1)
  y1 <- g + stats::rnorm(n, 0, sqrt(ve)) + s * stats::qnorm(p, sd = sqrt(2))
  got <- phenotype_value(pop, lq, la, var_e = ve, seed = 12, gxe = lb,
                         gxe_intercept = 0.3, var_env = 2)
  expect_equal(as.numeric(got), as.numeric(y1), tolerance = 0)
  expect_identical(attr(got, "gxe_value"),
                   gxe_value(pop, lq, lb, 0.3))
  expect_identical(attr(got, "genetic_value"), additive_value(pop, lq, la))
  # dominance branch, with a reference population and h2
  gd <- colSums(z * la + (z == 0) * ld)
  got_d <- phenotype_value(pop, lq, la, h2 = 0.5, d = ld, seed = 3, ref = pop)
  expect_equal(attr(got_d, "var_e"), stats::var(gd) * (1 - 0.5) / 0.5,
               tolerance = 0)
  expect_identical(attr(got_d, "genetic_value"), genotypic_value(pop, lq, la, ld))
})

test_that("no scorer expands the full dosage matrix, and gxe resolves once", {
  pop <- loci_pop()
  calls <- list()
  testthat::local_mocked_bindings(
    dosages = function(x, loci = NULL) {
      calls[[length(calls) + 1L]] <<- loci
      d <- pop$cis[loci, , drop = FALSE] + pop$trans[loci, , drop = FALSE] - 1L
      dimnames(d) <- list(pop$map$snp[loci], pop$ids)
      d
    }
  )
  invisible(additive_value(pop, lq, la))
  invisible(gxe_value(pop, lq, lb))
  invisible(genotypic_value(pop, lq, la, ld))
  expect_length(calls, 3L)
  expect_true(all(vapply(calls, function(l) !is.null(l) && length(l) == length(lq),
                         logical(1))))
  calls <- list()
  invisible(phenotype_value(pop, lq, la, var_e = 1, gxe = lb, seed = 1))
  expect_length(calls, 1L)                 # additive + G x E share one pass
})
