test_that("Kern.fun.0 Euclid matches -dist", {
  set.seed(1)
  Z <- matrix(rnorm(9), 3, 3)
  Om <- Kern.fun.0(Z, "Euclid")
  expect_equal(Om, -as.matrix(dist(Z)))
  expect_true(all(diag(Om) == 0))
  expect_true(isSymmetric(Om))
})

test_that("Kern.fun.0 Gauss and Gauss.W have expected shape and symmetry", {
  set.seed(2)
  Z <- matrix(rnorm(12), 4, 3)
  Om1 <- Kern.fun.0(Z, "Gauss")
  Om2 <- Kern.fun.0(Z, "Gauss.W")
  for (Om in list(Om1, Om2)) {
    expect_equal(dim(Om), c(4,4))
    expect_true(isSymmetric(Om))
    expect_true(all(is.finite(Om)))
  }
})
