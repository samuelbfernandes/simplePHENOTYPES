# Theory review F1-F6 of optimum_contribution() / sample_parents() (2026-12-01).

ocs_pop2c <- function() {
  data("SNP55K_maize282_maf04", envir = environment())
  as_population(SNP55K_maize282_maf04, individuals = 1:2)
}
named_G <- function(pop, G) { dimnames(G) <- list(pop$ids, pop$ids); G }

test_that("F1: an asymmetric G is rejected whatever its scale", {
  pop <- ocs_pop2c()
  G <- named_G(pop, 1e-9 * rbind(c(1, 1), c(.9, 1)))
  expect_error(optimum_contribution(pop, merit = c(0, .01), G = G, lambda = 1e9),
               "symmetric")
})

test_that("F2: a target between tied optima is met by blending them", {
  pop <- ocs_pop2c()
  G <- named_G(pop, diag(c(1, 4)))
  oc <- optimum_contribution(pop, merit = c(0, 0), G = G, target_coancestry = .5)
  expect_equal(oc$coancestry, .5, tolerance = 1e-6)
  expect_equal(sum(oc$contributions), 1)
})

test_that("F3: an explicit penalty near the double limit is solved", {
  pop <- ocs_pop2c()
  G <- named_G(pop, 2 * diag(2))
  oc <- optimum_contribution(pop, merit = c(0, 1.7e308), G = G, lambda = 1.7e308)
  expect_equal(unname(oc$contributions), c(.25, .75), tolerance = 1e-6)
})

test_that("F4: a slack max_coancestry at extreme scale reports lambda 0, not NaN", {
  pop <- ocs_pop2c()
  G <- named_G(pop, 1e-310 * diag(2))
  oc <- optimum_contribution(pop, merit = c(0, 1e308), G = G, max_coancestry = 1e-310)
  expect_identical(oc$lambda, 0)
})

test_that("F5: the exact optimum reached on the last iteration is not called non-converged", {
  pop <- ocs_pop2c()
  G <- named_G(pop, diag(2))
  expect_no_warning(oc <- optimum_contribution(pop, merit = c(0, 1), G = G,
                                               lambda = 2, max_iter = 1))
  expect_equal(unname(oc$contributions), c(.25, .75))
})

test_that("D1: a huge explicit penalty reaches the same optimum as its rescaled problem", {
  pop <- ocs_pop2c()
  G <- named_G(pop, 1e-101 * diag(2))
  oc <- optimum_contribution(pop, merit = c(0, 1), G = G, lambda = 1e101)
  expect_equal(unname(oc$contributions), c(0, 1), tolerance = 1e-6)
})

test_that("D2: with tied best merits a higher target coancestry is reachable at lambda 0", {
  pop <- ocs_pop2c()
  G <- named_G(pop, diag(2))
  expect_no_warning(oc <- optimum_contribution(pop, merit = c(1, 1), G = G,
                                               target_coancestry = .4))
  expect_equal(oc$coancestry, .4, tolerance = 1e-6)
  expect_equal(oc$merit, 1)
  # above the tied face's maximum (0.5) it is still unreachable, with a warning
  expect_warning(optimum_contribution(pop, merit = c(1, 1), G = G,
                                      target_coancestry = .6), "above")
})
