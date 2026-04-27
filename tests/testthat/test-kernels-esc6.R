test_that("Kern.fun_Esc6 returns a valid symmetric n x n matrix", {
  set.seed(4)
  Z <- cbind(rnorm(5), runif(5))
  Om <- Kern.fun_Esc6(Z)
  expect_equal(dim(Om), c(5,5))
  expect_true(is.numeric(Om))
  expect_true(isSymmetric(Om))
  expect_true(all(is.finite(Om)))
})
