# Theory review B1-B3 of optimum_contribution() / sample_parents() (2026-11-30).

ocs_pop2 <- function() {
  data("SNP55K_maize282_maf04", envir = environment())
  as_population(SNP55K_maize282_maf04, individuals = 1:2)
}

test_that("B1: a target is met when the needed penalty is far below 1 (large G, small merit)", {
  pop <- ocs_pop2()
  G <- 1e5 * diag(2); dimnames(G) <- list(pop$ids, pop$ids)
  merit <- c(1e-5, 0)
  for (arg in c("target_coancestry", "max_coancestry")) {
    oc <- do.call(optimum_contribution,
                  c(list(pop, merit = merit, G = G), stats::setNames(list(40000), arg)))
    expect_equal(oc$coancestry, 40000, tolerance = 1e-6)
    expect_equal(unname(oc$contributions), c(0.8872983346, 0.1127016654), tolerance = 1e-6)
  }
  # the same problem at the scale it used to work on gives the same contributions
  G1 <- diag(2); dimnames(G1) <- dimnames(G)
  oc1 <- optimum_contribution(pop, merit = c(1, 0), G = G1, target_coancestry = 0.4)
  expect_equal(unname(oc1$contributions), c(0.8872983346, 0.1127016654), tolerance = 1e-6)
})

test_that("B2: an indefinite G is rejected whatever its scale", {
  pop <- ocs_pop2()
  for (sc in c(1e-9, 1, 1e9)) {
    G <- sc * matrix(c(1, 2, 2, 1), 2); dimnames(G) <- list(pop$ids, pop$ids)
    expect_error(optimum_contribution(pop, merit = c(0, 0), G = G, lambda = 1e9 / sc),
                 "not positive semi-definite")
  }
  # a valid PSD matrix of tiny scale (and a singular one) still passes
  G <- 1e-9 * matrix(c(1, 1, 1, 1), 2); dimnames(G) <- list(pop$ids, pop$ids)
  expect_s3_class(optimum_contribution(pop, merit = c(1, 0), G = G, lambda = 1), "ocs")
})

test_that("B3: the documentation does not promise non-adjacent copies", {
  skip_if_no_source("R", "select_ocs.R")
  src <- readLines(testthat::test_path("..", "..", "R", "select_ocs.R"))
  expect_false(any(grepl("copies of a parent are not adjacent|not adjacent", src)))
})
