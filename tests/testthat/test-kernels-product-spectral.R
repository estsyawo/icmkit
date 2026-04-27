test_that("Uniform product sinc kernel matches formula", {
  set.seed(5)
  Z <- matrix(rnorm(6), 3, 2)
  A <- diffZ(Z)
  # construct by formula
  Om_formula <- {
    Om <- sin(A[,,1]) / A[,,1]; Om[A[,,1] == 0] <- 1
    for (k in 2:dim(A)[3]) {
      M <- sin(A[,,k]) / A[,,k]; M[A[,,k] == 0] <- 1
      Om <- Om * M
    }
    Om
  }
  Om_fun <- Kern.fun_muUnif(Z)
  expect_equal(Om_fun, Om_formula, tolerance = 1e-12)
  expect_true(isSymmetric(Om_fun))
  expect_true(all(diag(Om_fun) == 1))
})

test_that("Triangular spectral product kernel matches formula", {
  set.seed(6)
  Z <- matrix(rnorm(9), 3, 3)
  A <- diffZ(Z)
  Om_formula <- {
    Om <- -2 * (cos(A[,,1]) - 1) / (A[,,1]^2); Om[A[,,1] == 0] <- 1
    for (k in 2:dim(A)[3]) {
      M <- -2 * (cos(A[,,k]) - 1) / (A[,,k]^2); M[A[,,k] == 0] <- 1
      Om <- Om * M
    }
    Om
  }
  Om_fun <- Kern.fun_muTri(Z)
  expect_equal(Om_fun, Om_formula, tolerance = 1e-12)
  expect_true(isSymmetric(Om_fun))
  expect_true(all(diag(Om_fun) == 1))
})

test_that("Product CDF kernels run and return symmetric matrices", {
  set.seed(7)
  Z <- matrix(rnorm(8), 4, 2)
  Om_log <- Kern.fun_ProdCDF(Z, "Logistic")
  Om_cau <- Kern.fun_ProdCDF(Z, "Cauchy")
  for (Om in list(Om_log, Om_cau)) {
    expect_equal(dim(Om), c(4,4))
    expect_true(isSymmetric(Om))
    expect_true(all(is.finite(Om)))
  }
})
