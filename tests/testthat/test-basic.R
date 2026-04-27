library(testthat)

test_that("icm_lmreg0.fit returns an iv-style fit with robust SEs", {
  set.seed(123)
  n <- 30
  Z <- matrix(rnorm(n), n, 1)
  X <- Z + rnorm(n, sd = 0.2)
  Y <- 1 + 2 * X + rnorm(n, sd = 0.3)

  fit <- icm_lmreg0.fit(Y = Y, X = X, Z = Z)

  expect_s3_class(fit, "ivreg")
  expect_true("ICM" %in% class(fit))
  expect_equal(length(fit$HC_Std.Err), length(coef(fit)))
  expect_equal(nrow(fit$Z), n)
  expect_equal(fit$effective_instruments, fit$Zhat)
  expect_equal(nrow(fit$Zhat), n)
})

test_that("formula wrappers delegate to fit interfaces", {
  set.seed(122)
  dat <- data.frame(
    y = rnorm(30),
    x = rnorm(30),
    z = rnorm(30),
    w = runif(30, 0.5, 1.5),
    g = rep(1:5, each = 6)
  )

  mfit <- mmd_reg0(y ~ x, data = dat, instruments = ~ z)
  expect_s3_class(mfit, "ivreg")
  expect_equal(as.character(mfit$formula), as.character(y ~ x))

  lfit <- icm_lmreg0(y ~ x, data = dat, instruments = ~ z)
  expect_s3_class(lfit, "ivreg")
  expect_equal(as.character(lfit$formula), as.character(y ~ x))

  mfit1 <- mmd_reg1(
    y ~ x,
    data = dat,
    instruments = ~ z,
    weights = "w",
    cluster = "g"
  )
  expect_s3_class(mfit1, "ivreg")
  expect_equal(as.character(mfit1$formula), as.character(y ~ x))

  lfit2 <- icm_lmreg1(
    y ~ x,
    data = dat,
    instruments = ~ z,
    weights = "w",
    cluster = "g"
  )
  expect_s3_class(lfit2, "ivreg")
  expect_equal(as.character(lfit2$formula), as.character(y ~ x))

  sfit <- summary(lfit)
  expect_s3_class(sfit, "summary_icm_reg")
  expect_true(all(c("Estimate", "Std. Error", "t value", "Pr(>|t|)") %in% colnames(sfit$coefficients)))
})

test_that("icm_lmreg0.fit does not guess that square instruments are precomputed", {
  set.seed(124)
  n <- 12
  Z <- matrix(rnorm(n * n), n, n)
  X <- Z[, 1, drop = FALSE] + rnorm(n, sd = 0.1)
  Y <- 1 + 1.5 * X + rnorm(n, sd = 0.2)

  fit <- icm_lmreg0.fit(Y = Y, X = X, Z = Z, precomputed = FALSE)
  expect_s3_class(fit, "ivreg")

  K <- diag(n)
  expect_error(
    icm_lmreg0.fit(Y = Y, X = X, Z = Z, precomputed = TRUE),
    "must be symmetric",
    fixed = TRUE
  )

  fit_pre <- suppressWarnings(icm_lmreg0.fit(Y = Y, X = X, Z = K, precomputed = TRUE))
  expect_s3_class(fit_pre, "ivreg")
})

test_that("icm_lmreg1.fit supports clustering and weights", {
  set.seed(456)
  n <- 40
  Z <- matrix(rnorm(n), n, 1)
  X <- Z + rnorm(n, sd = 0.25)
  Y <- 0.5 + 1.5 * X + rnorm(n, sd = 0.4)
  w <- runif(n, 0.5, 1.5)
  cl <- rep(1:5, each = 8)

  fit <- icm_lmreg1.fit(Y = Y, X = X, Z = Z, weights = w, cluster = cl)

  expect_s3_class(fit, "ivreg")
  expect_true("ICM" %in% class(fit))
  expect_equal(nrow(fit$Mz), n)
  expect_equal(ncol(fit$Mz), n)
  expect_equal(fit$effective_instruments, fit$Zhat)
  expect_equal(nrow(fit$Zhat), n)
  expect_equal(length(fit$HC_Std.Err), length(coef(fit)))
})

test_that("mmd_reg1.fit is the Euclidean special case of icm_lmreg1.fit", {
  set.seed(455)
  n <- 30
  Z <- matrix(rnorm(n), n, 1)
  X <- Z + rnorm(n, sd = 0.2)
  Y <- 0.5 + 1.5 * X + rnorm(n, sd = 0.3)
  w <- runif(n, 0.5, 1.5)
  cl <- rep(1:5, each = 6)

  mfit1 <- mmd_reg1.fit(Y = Y, X = X, Z = Z, weights = w, cluster = cl)
  ifit1 <- icm_lmreg1.fit(Y = Y, X = X, Z = Z, weights = w, cluster = cl, Kern = "Euclid")

  expect_equal(unname(coef(mfit1)), unname(coef(ifit1)))
  expect_equal(unname(mfit1$HC_Std.Err), unname(ifit1$HC_Std.Err))
})

test_that("mmd_reg0.fit and icm_lmreg1.fit honour the precomputed flag", {
  set.seed(457)
  n <- 15
  Zsq <- matrix(rnorm(n * n), n, n)
  X <- Zsq[, 1, drop = FALSE] + rnorm(n, sd = 0.2)
  Y <- 0.3 + 1.2 * X + rnorm(n, sd = 0.2)

  mfit <- mmd_reg0.fit(Y = Y, X = X, Z = Zsq, precomputed = FALSE)
  expect_s3_class(mfit, "ivreg")
  expect_error(
    mmd_reg0.fit(Y = Y, X = X, Z = Zsq, precomputed = TRUE),
    "must be symmetric",
    fixed = TRUE
  )

  lfit2 <- icm_lmreg1.fit(Y = Y, X = X, Z = Zsq, precomputed = FALSE)
  expect_s3_class(lfit2, "ivreg")
  expect_error(
    icm_lmreg1.fit(Y = Y, X = X, Z = Zsq, precomputed = TRUE),
    "must be symmetric",
    fixed = TRUE
  )

  expect_error(
    icm_lmreg1.fit(Y = Y, X = X, Z = Zsq, cluster = 1:3),
    "'cluster' must have length equal to the number of observations.",
    fixed = TRUE
  )
})

test_that("icm_nlmreg.fit estimates a simple nonlinear model", {
  set.seed(789)
  n <- 60
  X <- matrix(runif(n, 0.5, 1.5), n, 1)
  Z <- X
  theta0 <- 1.25
  Y <- X[, 1] * theta0^2 + X[, 1]^2 * theta0 + rnorm(n, sd = 0.05)

  u.fun <- function(theta, Y, X) Y - X[, 1] * theta^2 - X[, 1]^2 * theta
  Xg.fun <- function(theta, X) matrix(-2 * X[, 1] * theta - X[, 1]^2, ncol = 1)

  fit <- icm_nlmreg.fit(
    strtpar = list(-3, 3),
    u.fun = u.fun,
    Xg.fun = Xg.fun,
    Y = Y,
    X = X,
    Z = Z
  )

  expect_true(is.list(fit))
  expect_true("ICM" %in% class(fit))
  expect_equal(length(fit$coefficients), 1)
  expect_lt(abs(fit$coefficients - theta0), 0.5)
  expect_equal(length(fit$HC_Std.Err), 1)
  expect_s3_class(fit, "icm_nlmreg_fit")
  expect_equal(nrow(fit$Gmat), n)
  expect_equal(nrow(fit$IF_mat), n)
  expect_equal(nrow(fit$Z), n)

  chi_out <- icm_chi_test(fit, Kern = "Euclid")
  expect_true(all(c("chi2", "p.value") %in% names(chi_out)))

  multb_out <- icm_multb_test(fit, B = 19)
  expect_true(all(c("statistic", "p.value") %in% names(multb_out)))
})

test_that("icm_nlmreg formula wrapper preprocesses data correctly", {
  set.seed(792)
  dat <- data.frame(
    x = runif(40, 0.5, 1.5),
    z = rnorm(40)
  )
  dat$y <- exp(0.8 * dat$x) + rnorm(40, sd = 0.05)

  u.fun <- function(theta, Y, X) Y - exp(X[, 1] * theta)
  Xg.fun <- function(theta, X) matrix(-X[, 1] * exp(X[, 1] * theta), ncol = 1)

  fit <- icm_nlmreg(
    y ~ x,
    data = dat,
    strtpar = 0.5,
    u.fun = u.fun,
    Xg.fun = Xg.fun,
    instruments = ~ z
  )

  expect_true(is.list(fit))
  expect_true("ICM" %in% class(fit))
  expect_equal(as.character(fit$formula), as.character(y ~ x))

  sfit <- summary(fit)
  expect_s3_class(sfit, "summary_icm_reg")
  expect_true(all(c("Estimate", "Std. Error", "z value", "Pr(>|z|)") %in% colnames(sfit$coefficients)))
})

test_that("icm_nlmreg.fit honours the precomputed flag", {
  set.seed(791)
  n <- 25
  X <- matrix(runif(n, 0.5, 1.5), n, 1)
  Zsq <- matrix(rnorm(n * n), n, n)
  Y <- 1.1 * X[, 1] + rnorm(n, sd = 0.05)

  u.fun <- function(theta, Y, X) Y - X[, 1] * theta
  Xg.fun <- function(theta, X) matrix(-X[, 1], ncol = 1)

  fit <- icm_nlmreg.fit(
    strtpar = 0,
    u.fun = u.fun,
    Xg.fun = Xg.fun,
    Y = Y,
    X = X,
    Z = Zsq,
    precomputed = FALSE
  )
  expect_true("ICM" %in% class(fit))

  expect_error(
    icm_nlmreg.fit(
      strtpar = 0,
      u.fun = u.fun,
      Xg.fun = Xg.fun,
      Y = Y,
      X = X,
      Z = Zsq,
      precomputed = TRUE
    ),
    "must be symmetric",
    fixed = TRUE
  )

  expect_error(
    icm_nlmreg.fit(
      strtpar = 0,
      u.fun = u.fun,
      Xg.fun = Xg.fun,
      Y = Y,
      X = X,
      Z = X,
      cluster = 1:3
    ),
    "'cluster' must have length equal to the number of observations.",
    fixed = TRUE
  )
})

test_that("icm_nlmreg.fit validates and accepts non-negative weights", {
  set.seed(790)
  n <- 40
  X <- matrix(runif(n, 0.5, 1.5), n, 1)
  Z <- X
  Y <- 1.2 * X[, 1] + rnorm(n, sd = 0.05)
  w <- runif(n, 0.2, 1.8)

  u.fun <- function(theta, Y, X) Y - X[, 1] * theta
  Xg.fun <- function(theta, X) matrix(-X[, 1], ncol = 1)

  fit <- icm_nlmreg.fit(
    strtpar = 0,
    u.fun = u.fun,
    Xg.fun = Xg.fun,
    Y = Y,
    X = X,
    Z = Z,
    weights = w
  )

  expect_true(is.list(fit))
  expect_equal(length(fit$HC_Std.Err), 1)

  expect_error(
    icm_nlmreg.fit(
      strtpar = 0,
      u.fun = u.fun,
      Xg.fun = Xg.fun,
      Y = Y,
      X = X,
      Z = Z,
      weights = c(w[-1], -0.1)
    ),
    "'weights' must be non-negative.",
    fixed = TRUE
  )
})

test_that("test objects have friendly print methods", {
  set.seed(112)
  n <- 40
  U <- rnorm(n)
  Z <- matrix(rnorm(n), n, 1)

  mod <- lm(U ~ 1, x = TRUE, y = TRUE)
  mod$Z <- Z

  chi_out <- icm_chi_test(mod, Kern = "Euclid")
  expect_s3_class(chi_out, "icm_chi_test_result")
  expect_output(print(chi_out), "ICM chi\\^2 Specification Test")

  lmb_out <- icm_lmb_test(mod, B = 19)
  expect_s3_class(lmb_out, "icm_lmb_test_result")
  expect_output(print(lmb_out), "Bootstrap ICM Specification Test")

  glm_dat <- data.frame(x = rnorm(n))
  glm_dat$y <- rbinom(n, 1, plogis(glm_dat$x))
  glm_mod <- glm(y ~ x, data = glm_dat, family = binomial(), x = TRUE, y = TRUE)
  glm_mod$Z <- as.matrix(glm_dat$x)
  multb_out <- icm_multb_test(glm_mod, B = 19)
  expect_s3_class(multb_out, "icm_multb_test_result")
  expect_output(print(multb_out), "Multiplier-Bootstrap ICM Specification Test")
})

test_that("icm_lmb_test supports intercept-only lm mean-independence tests", {
  set.seed(111)
  n <- 40
  U <- rnorm(n)
  Z <- matrix(rnorm(n), n, 1)

  mod <- lm(U ~ 1, x = TRUE, y = TRUE)
  mod$Z <- Z

  out <- icm_lmb_test(mod, B = 19)
  expect_true(is.list(out))
  expect_true(all(c("statistic", "p.value") %in% names(out)))
  expect_true(is.finite(out$statistic))
  expect_true(is.finite(out$p.value))
})

test_that("miscellaneous divergence helpers return objects of expected shape", {
  set.seed(321)
  U <- rnorm(20)
  Z <- matrix(rnorm(40), 20, 2)

  expect_true(is.numeric(MDD(U, Z)))

  Umat <- cbind(U, U^2)
  mddm <- MDDM(Umat, Z)
  expect_equal(dim(mddm), c(2, 2))
})

test_that("wild bootstrap weights have the expected dimensions", {
  w <- wmat.mammen(n = 12, B = 7, seed = 1)
  expect_equal(dim(w), c(12, 7))

  cl <- rep(1:3, each = 4)
  wc <- wmat.mammen(n = 12, B = 5, seed = 1, cluster = cl)
  expect_equal(dim(wc), c(12, 5))
  expect_equal(wc[1, ], wc[2, ])
})

test_that("kClassIVreg.fit and icm_lmb_test run on simple inputs", {
  set.seed(654)
  n <- 50
  Z <- matrix(rnorm(n), n, 1)
  X <- Z + rnorm(n, sd = 0.2)
  Y <- 1 + 1.75 * X + rnorm(n, sd = 0.3)

  kfit <- kClassIVreg.fit(Y = Y, X = X, Z = Z)
  expect_s3_class(kfit, "ivreg")
  expect_true("KClass" %in% class(kfit))
  expect_equal(length(kfit$HC_Std.Err), length(coef(kfit)))

  ifit <- icm_lmreg1.fit(Y = Y, X = X, Z = Z)
  test_out <- icm_lmb_test(ifit, B = 19)
  expect_true(is.list(test_out))
  expect_true(all(c("statistic", "p.value") %in% names(test_out)))

  ifit_w <- icm_lmreg1.fit(Y = Y, X = X, Z = Z, weights = runif(n, 0.5, 1.5))
  test_out_w <- icm_lmb_test(ifit_w, B = 19)
  expect_true(is.list(test_out_w))
  expect_true(all(c("statistic", "p.value") %in% names(test_out_w)))

  chi_out <- icm_chi_test(ifit, Kern = "Euclid")
  expect_true(all(c("chi2", "p.value") %in% names(chi_out)))
})

test_that("icm_multb_test supports lm, ivreg, and glm objects", {
  set.seed(655)
  n <- 60
  z <- rnorm(n)
  x <- z + rnorm(n, sd = 0.2)
  y <- 1 + 1.5 * x + rnorm(n, sd = 0.3)

  mod_lm <- lm(y ~ x, x = TRUE, y = TRUE)
  mod_lm$Z <- cbind(x, z)
  out_lm <- icm_multb_test(mod_lm, B = 29)
  expect_true(all(c("statistic", "p.value") %in% names(out_lm)))

  mod_iv <- ivreg::ivreg(y ~ x | z, x = TRUE, y = TRUE)
  out_iv <- icm_multb_test(mod_iv, B = 29)
  expect_true(all(c("statistic", "p.value") %in% names(out_iv)))

  Xiv <- stats::model.matrix(mod_iv, component = "regressors")
  Ziv <- stats::model.matrix(mod_iv, component = "instruments")
  Zp_iv <- Ziv %*% solve(crossprod(Ziv)) %*% crossprod(Ziv, Xiv)
  out_iv_custom <- icm_multb_test(mod_iv, B = 29, Zker = Ziv, Zp = Zp_iv)
  expect_true(all(c("statistic", "p.value") %in% names(out_iv_custom)))

  mod_icm <- icm_lmreg1.fit(Y = y, X = x, Z = z)
  out_icm <- icm_multb_test(mod_icm, B = 29)
  expect_true(all(c("statistic", "p.value") %in% names(out_icm)))

  ybin <- rbinom(n, 1, plogis(0.5 + 0.8 * x))
  mod_glm <- glm(ybin ~ x, family = binomial(), x = TRUE, y = TRUE)
  mod_glm$Z <- cbind(x, z)
  out_glm <- icm_multb_test(mod_glm, B = 29)
  expect_true(all(c("statistic", "p.value") %in% names(out_glm)))
})
