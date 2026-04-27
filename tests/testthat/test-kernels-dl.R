# helper: DL kernel in 1D for exact comparison
dl_kernel_1d <- function(z) {
  n <- length(z)
  Om <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      s <- 0
      for (l in 1:n) s <- s + as.integer(z[i] <= z[l]) * as.integer(z[j] <= z[l])
      Om[i, j] <- s / n
    }
  }
  Om
}

test_that("Kern.fun_DL matches 1D DL definition on a small example", {
  z <- c(1, 3, 2)  # 1D
  Z <- matrix(z, ncol = 1)
  Om_c <- Kern.fun_DL(Z)
  Om_r <- dl_kernel_1d(z)
  expect_equal(Om_c, Om_r, tolerance = 1e-12)
  expect_true(isSymmetric(Om_c))
  expect_equal(diag(Om_c), rowSums(outer(z, z, function(a,b) as.integer(a <= b))) / length(z))
})
