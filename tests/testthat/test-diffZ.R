test_that("diffZ returns correct antisymmetric 3D array", {
  Z <- matrix(c(1, 4,
                3, 5,
                2, 1), nrow = 3, byrow = TRUE) # 3 x 2
  A <- diffZ(Z)
  expect_equal(dim(A), c(3, 3, 2))

  # diagonals are zero
  for (k in 1:2) expect_true(all(diag(A[,,k]) == 0))

  # antisymmetry: A[j,i,] = -A[i,j,]
  expect_equal(A[2,1,], -A[1,2,])
  expect_equal(A[3,1,], -A[1,3,])
  expect_equal(A[3,2,], -A[2,3,])

  # manual check for a couple entries
  expect_equal(as.numeric(A[2,1,]), Z[2, ] - Z[1, ])
  expect_equal(as.numeric(A[3,2,]), Z[3, ] - Z[2, ])
})
