test_that("Kern.fun dispatcher agrees with specific constructors", {
  set.seed(10)
  Z <- matrix(rnorm(10), 5, 2)
  expect_equal(Kern.fun(Z, "DL"), Kern.fun_DL(Z))
  expect_equal(Kern.fun(Z, "Esc6"), Kern.fun_Esc6(Z))

  # Euclid.alpha mapping
  expect_equal(Kern.fun(Z, "Euclid.alpha", alf = 1.25),
               Kern.fun_Euclid.a(Z, alpha = 1.25))
})

test_that("WMD/WMDF require X and Y", {
  set.seed(11)
  Z <- matrix(rnorm(10), 5, 2)
  expect_error(Kern.fun.0(Z, "WMD"), "requires both X and Y", fixed = FALSE)
  expect_error(Kern.fun.0(Z, "WMDF"), "requires both X and Y", fixed = FALSE)
})

test_that("Unknown kernel throws an informative error", {
  Z <- matrix(1:6, 3, 2)
  expect_error(Kern.fun.0(Z, "NotAKernel"), "not available", fixed = FALSE)
})
