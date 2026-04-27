library(testthat)
test_that("placeholders work", {
  expect_error(icm_reg(y ~ x, data.frame(x=1:3, y=1:3)))
  expect_error(icm_spec_test(NULL))
})
