#===============================================================================#
#' ICM-Based \eqn{\chi^2} Specification Test
#'
#' Implements the pivotal integrated conditional moment (ICM) \eqn{\chi^2}-test
#' for specification and mean-independence as developed in
#' \insertRef{jiang_tsyawo}{icmkit}.
#'
#' The null hypothesis is
#' \deqn{\mathbb{E}[U \mid Z] = \mathbb{E}[U] \quad \text{a.s.}}
#' where \eqn{U} typically denotes regression residuals.
#'
#' @param mod A model object containing residuals \eqn{U} and instruments \eqn{Z}.
#'   Supported classes currently include:
#'   \itemize{
#'     \item \code{"lm"}: linear regression; residuals are taken from
#'       \code{residuals(mod)}. The instrument matrix \eqn{Z} must be supplied
#'       as \code{mod$Z}.
#'     \item \code{"glm"}: generalised linear models; residuals from
#'       \code{mod$y - mod$fitted.values}, with gradient/influence obtained via
#'       \code{infl.glm()} and instruments specified in \code{mod$Z}.
#'     \item \code{"ivreg"}: 2SLS / linear IV models fitted by
#'       \code{ivreg::ivreg()}, with influence functions from
#'       \code{infl.ivreg()} and instruments specified in \code{mod$Z} if they
#'       differ from the internal instrument matrix.
#'   }
#'
#'   Alternatively, \code{mod} may be a list with elements
#'   \code{U}, \code{Z}, \code{Gmat}, and \code{IF_mat}, corresponding exactly
#'   to the arguments of \code{icm_chi_test.0()}. In that case, the function
#'   directly passes these to \code{icm_chi_test.0()}.
#'
#' @param Kern Character string specifying the ICM kernel type.
#'   Supported options include:
#'   \itemize{
#'     \item \code{"Unif"} (product uniform spectral kernel),
#'     \item \code{"muTri"} (product triangular kernel),
#'     \item \code{"Euclid.alpha"} (powered Euclidean distance),
#'     \item \code{"Logistic"}, \code{"Cauchy"} (product CDF kernels),
#'     \item any kernel supported by \code{Kern.fun.0()}.
#'   }
#'
#' @param h.fun Optional function mapping \code{Z} (an \eqn{n \times p_Z} matrix)
#'   to a numeric vector of length \eqn{n}. This function defines the
#'   *assistant random variable* (ARV) for the \eqn{\chi^2}-test.
#'   If omitted, the default ARV is
#'   \deqn{h(Z_i) = \exp\!\left(\frac{\sum_j Z_{ij}}{\sqrt{p_Z}}\right).}
#'
#' @param alf Numeric scalar used when \code{Kern == "Euclid.alpha"}.
#'
#' @details
#' The kernel matrix is constructed by \code{Kern.fun()}, which wraps several
#' well-known ICM kernels.
#'
#' The statistic is
#' \deqn{\chi^2_n = n \, \delta_h^\top \Omega^+ \delta_h,}
#' where \eqn{\delta_h} is the ICM parameter estimate, \eqn{\Omega^+} is a
#' generalized inverse of its asymptotic covariance matrix, and, under the null,
#' \eqn{\chi^2_n \overset{d}{\to} \chi^2_1}.
#'
#' @return A list with elements:
#' \describe{
#'   \item{\code{chi2}}{\eqn{\chi^2} test statistic.}
#'   \item{\code{p.value}}{Corresponding p-value.}
#'   \item{\code{delta_h}}{Estimate of the ICM parameter \eqn{\delta_h}.}
#'   \item{\code{Omg}}{\eqn{2 \times 2} estimated covariance matrix.}
#'   \item{\code{OmgGInv}}{Generalized inverse of \code{Omg}.}
#'   \item{\code{lam.OmgGInv}}{Eigenvalues used in the inversion step.}
#' }
#'
#' @references
#' \insertRef{jiang_tsyawo}{icmkit}
#'
#' @examples
#' # Under the null: U independent of Z
#' n <- 250; set.seed(12)
#' U  <- rnorm(n)
#' Z1 <- matrix(sqrt(rchisq(n, df = 1)))
#'
#' mod <- lm(U ~ 1, x = TRUE)  # mean-independence; residuals = U - mean(U)
#' mod$Z <- Z1                           # user-supplied instruments
#'
#' icm_chi_test(mod,"Euclid")
#'
#' # Under the alternative (U correlated with Z)
#'
#' Z2    <- sqrt(12) * pnorm(U) + Z1
#' mod$Z <- Z2
#' icm_chi_test(mod,"Euclid")
#'
#' @export
icm_chi_test <- function(mod, Kern = "Gauss", h.fun = NULL, alf = 1.0) {

  # Case 1: known model classes -----------------------------------------------
  if (inherits(mod, "icm_nlmreg_fit")) {
    if (is.null(mod$Z)) {
      stop("Nonlinear ICM fits must contain the original conditioning variables in 'Z'.")
    }
    U        <- stats::residuals(mod)
    Z        <- mod$Z
    obj.infl <- infl.icm_nonlinear(mod)

  } else if (inherits(mod, "ICM")) {
    Z <- if (!is.null(mod$effective_instruments)) {
      mod$effective_instruments
    } else if (!is.null(mod$Zhat)) {
      mod$Zhat
    } else {
      stop("Linear ICM fits must contain stored effective instruments in 'Zhat'.")
    }
    U        <- stats::residuals(mod)
    obj.infl <- infl.icm_linear(mod)

  } else if (inherits(mod, "lm")) {
    if (is.null(mod$Z)) stop("For 'lm' models, instruments must be supplied as mod$Z.")
    U        <- stats::residuals(mod)
    Z        <- mod$Z
    obj.infl <- infl.lm(mod)

  } else if (inherits(mod, "ivreg")) {
    if (is.null(mod$Z)) {
      # if user hasn't overridden instruments, default to ivreg's instrument matrix
      Z <- stats::model.matrix(mod, component = "instruments")
    } else {
      Z <- mod$Z
    }
    U        <- mod$y - mod$fitted.values
    obj.infl <- infl.ivreg(mod)

  } else if (inherits(mod, "glm")) {
    if (is.null(mod$Z)) stop("For 'glm' models, instruments must be supplied as mod$Z.")
    U        <- mod$y - mod$fitted.values
    Z        <- mod$Z
    obj.infl <- infl.glm(mod)

    # Case 2: user-specified list -----------------------------------------------
  } else if (is.list(mod)) {
    required <- c("U", "Z", "Gmat", "IF_mat")
    if (!all(required %in% names(mod))) {
      stop(
        "For generic list input, 'mod' must contain components: ",
        paste(required, collapse = ", "), "."
      )
    }
    U        <- mod$U
    Z        <- mod$Z
    obj.infl <- list(Gmat = mod$Gmat, IF_mat = mod$IF_mat)

  } else {
    stop("Unsupported 'mod' class. Use an 'lm', 'glm', 'ivreg' object, ",
         "or a list with components U, Z, Gmat, and IF_mat.")
  }

  # Pass objects to low-level test
  icm_chi_test.0(
    U      = U,
    Z      = Z,
    Kern   = Kern,
    Gmat   = obj.infl$Gmat,
    IF_mat = obj.infl$IF_mat,
    h.fun  = h.fun,
    alf    = alf
  )
}
#===============================================================================#


#===============================================================================#
#' ICM-Based \eqn{\chi^2} Specification Test
#'
#' Implements the pivotal integrated conditional moment (ICM) \eqn{\chi^2}-test
#' for specification and mean-independence as developed in
#' \insertRef{jiang_tsyawo}{icmkit}.
#'
#' The null hypothesis is
#' \deqn{\mathbb{E}[U \mid Z] = \mathbb{E}[U] \quad \text{a.s.}}
#' where \eqn{U} typically denotes regression residuals.
#'
#' This function is a low-level routine intended for internal use and simulation
#' studies. A higher-level wrapper will typically provide \code{U}, \code{Gmat},
#' and \code{IF_mat} automatically.
#'
#' @param U Numeric vector of length \eqn{n} containing residuals.
#' @param Z Numeric matrix of instruments of dimension \eqn{n \times p_Z}.
#'
#' @param Kern Character string specifying the ICM kernel type.
#'   Supported options include:
#'   \itemize{
#'     \item \code{"Unif"} (product uniform spectral kernel),
#'     \item \code{"muTri"} (product triangular kernel),
#'     \item \code{"Euclid.alpha"} (powered Euclidean distance),
#'     \item \code{"Logistic"}, \code{"Cauchy"} (product CDF kernels),
#'     \item any kernel supported by \code{Kern.fun.0()}.
#'   }
#'
#' @param Gmat Numeric matrix \eqn{n \times p_\theta} containing
#'   \eqn{\frac{\partial U(X;\theta)}{\partial \theta'}} evaluated at the estimator
#'   of \eqn{\theta}.
#'   For mean-independence tests, \eqn{\theta = \mathbb{E}[U]} and \code{Gmat}
#'   reduces to a column of ones.
#'
#' @param IF_mat Numeric matrix \eqn{n \times p_\theta} containing the influence
#'   function of the estimator of \eqn{\theta}.
#'   The covariance estimator for \eqn{\theta} is
#'   \code{crossprod(IF_mat) / n}.
#'
#' @param h.fun Optional function mapping \code{Z} (an \eqn{n \times p_Z} matrix)
#'   to a numeric vector of length \eqn{n}.
#'   This function defines the *assistant random variable* (ARV) for the
#'   \eqn{\chi^2}-test.
#'   If omitted, the default ARV is:
#'   \deqn{h(Z_i) = \exp\!\left(\frac{\sum_j Z_{ij}}{\sqrt{p_Z}}\right).}
#'
#' @param alf Numeric scalar used when \code{Kern == "Euclid.alpha"}.
#'
#' @details
#' The kernel matrix is constructed by \code{Kern.fun()} which wraps several
#' well-known ICM kernels.
#'
#' The statistic is:
#' \deqn{\chi^2_n = n \, \delta_h^\top \Omega^+ \delta_h,}
#' where \eqn{\delta_h} is the ICM parameter estimate, \eqn{\Omega^+} is a
#' generalized inverse of its asymptotic covariance matrix, and under the null
#' \eqn{\chi^2_n \overset{d}{\to} \chi^2_1}.
#'
#' @return A list with elements:
#' \describe{
#'   \item{\code{chi2}}{\eqn{\chi^2} test statistic.}
#'   \item{\code{p.value}}{Corresponding p-value.}
#'   \item{\code{delta_h}}{Estimate of the ICM parameter \eqn{\delta_h}.}
#'   \item{\code{Omg}}{\eqn{2 \times 2} estimated covariance matrix.}
#'   \item{\code{OmgGInv}}{Generalized inverse of \code{Omg}.}
#'   \item{\code{lam.OmgGInv}}{Eigenvalues used in the inversion step.}
#' }
#'
#' @references
#' \insertRef{jiang_tsyawo}{icmkit}
#'
#' @examples
#' # Under the null: U independent of Z
#' n <- 50; set.seed(12)
#' U <- rnorm(n)
#' Z <- matrix(sqrt(rchisq(n, df = 1)))
#'
#' Gmat   <- matrix(1, n, 1)               # derivative dU/dθ for θ = E[U]
#' IF_mat <- matrix((U - mean(U))/sqrt(n)) # influence function for sample mean
#'
#' icm_chi_test.0(U, Z, Kern = "Euclid", Gmat = Gmat, IF_mat = IF_mat)
#'
#' # Under the alternative (U correlated with Z)
#' Z2 <- sqrt(12)*pnorm(U) + Z
#' icm_chi_test.0(U, Z2, Kern = "Euclid", Gmat = Gmat, IF_mat = IF_mat)
#'
#' @export
icm_chi_test.0 <- function(U, Z, Kern = "Gauss", Gmat, IF_mat,
                           h.fun = NULL, alf = 1.0) {
  U <- U - mean(U)
  sd.U <- stats::sd(U); U <- U / sd.U
  n <- length(U); df <- 1
  Z <- as.matrix(Z)
  if (is.null(h.fun)) {
    hZ <- exp(apply(Z, 1, sum) / sqrt(ncol(Z)))
  } else {
    hZ <- h.fun(Z)
  }
  hZ <- 2 * hZ / sd(hZ)
  V <- cbind(hZ, U - hZ)

  # compute kernel
  Ker <- Kern.fun(Z, Kern = Kern, alf = alf); diag(Ker) <- 0.0

  # estimate delta_h
  delta_h <- c(t(V) %*% Ker %*% U / (n * (n - 1)))

  # influence-function–based covariance estimation
  psi.1 <- 0.5 * (c(U) * Ker %*% V + c(Ker %*% c(U)) * V) / (n - 1)
  Xi <- -Gmat / sd.U
  Ut <- cbind(0, U)
  Mn <- t(V + Ut) %*% Ker %*% Xi
  Mn <- Mn / (n * (n - 1))
  Omg <- stats::cov(2 * psi.1 + t(Mn %*% t(IF_mat)))

  EOmg <- eigen(Omg)
  id <- which(EOmg$values >= EOmg$values[1] * n^(-1 / 3))
  EOmg$values[-id] <- 0
  EOmg$values[id] <- 1 / c(EOmg$values[id])

  # generalised inverse
  OmgGInv <- EOmg$vectors %*% diag(EOmg$values) %*% t(EOmg$vectors)

  # test statistic and p-value
  chi2 <- n * c(t(delta_h) %*% OmgGInv %*% delta_h)
  p.value <- 1 - stats::pchisq(chi2, df = df)

  list(
    chi2 = chi2,
    p.value = p.value,
    delta_h = delta_h,
    Omg = Omg,
    OmgGInv = OmgGInv,
    lam.OmgGInv = EOmg$values,
    kernel = Kern
  ) -> ans
  class(ans) <- c("icm_chi_test_result", "icm_test_result")
  ans
}
#===============================================================================


#===============================================================================#
#' Multiplier-Bootstrap ICM Specification Test
#'
#' Conducts a multiplier-bootstrap integrated conditional moment (ICM)
#' specification test for fitted linear and generalized linear models.
#'
#' Supported model classes include:
#' \itemize{
#'   \item \code{"lm"} objects fitted by [stats::lm()].
#'   \item \code{"ivreg"} objects fitted by \code{ivreg::ivreg()}.
#'   \item \code{"glm"} objects fitted by [stats::glm()].
#' }
#'
#' For \code{"lm"} and \code{"glm"} objects, users may supply an instrument
#' matrix as \code{rObj$Z}. If omitted, the test defaults to the regressor matrix
#' for \code{"lm"} objects and the GLM score-gradient matrix for
#' \code{"glm"} objects.
#'
#' @param rObj A fitted model object.
#' @param wmat Optional \eqn{n \times B} matrix of multiplier weights. If
#'   omitted, Mammen weights are generated internally.
#' @param B Number of multiplier-bootstrap draws. Defaults to \code{999}.
#' @param Kern Character string specifying the kernel used in the ICM statistic.
#' @param Zker Optional \eqn{n \times p} matrix used to construct the kernel
#'   part of the test statistic. If omitted, a class-specific default is used.
#' @param Zp Optional \eqn{n \times q} matrix spanning the nuisance projection
#'   space. If omitted, a class-specific default is used. This argument allows
#'   users to supply flexible first-stage or nuisance projections directly.
#'
#' @details
#' The test computes a residual-based quadratic-form statistic after projecting
#' out the nuisance tangent space determined by the fitted model. A
#' multiplier-bootstrap approximation is then used to obtain the p-value.
#'
#' For IV models, the default projection matrix uses the fitted linear
#' projection of regressors on instruments, \eqn{E[X \mid Z]}, rather than the
#' raw regressor matrix. Users can override either the kernel-side variable
#' (\code{Zker}) or the nuisance projection (\code{Zp}) directly.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{statistic}}{Observed ICM test statistic.}
#'   \item{\code{p.value}}{Multiplier-bootstrap p-value.}
#' }
#'
#' @references
#' \insertRef{escanciano-2024gaussian}{icmkit}
#'
#' @examples
#' n <- 80; set.seed(12)
#' x <- rnorm(n)
#' z <- x + rnorm(n, sd = 0.3)
#' y <- 1 + x + rnorm(n)
#'
#' mod_lm <- lm(y ~ x, x = TRUE, y = TRUE)
#' mod_lm$Z <- cbind(x, z)
#' icm_multb_test(mod_lm, B = 99)
#'
#' mod_iv <- ivreg::ivreg(y ~ x | z, x = TRUE, y = TRUE)
#' icm_multb_test(mod_iv, B = 99)
#'
#' # User-supplied nuisance projection
#' Xiv <- stats::model.matrix(mod_iv, component = "regressors")
#' Ziv <- stats::model.matrix(mod_iv, component = "instruments")
#' Zp_iv <- Ziv %*% solve(crossprod(Ziv)) %*% crossprod(Ziv, Xiv)
#' icm_multb_test(mod_iv, B = 99, Zp = Zp_iv)
#'
#' mod_glm <- glm((y > mean(y)) ~ x, family = binomial(), x = TRUE, y = TRUE)
#' mod_glm$Z <- cbind(x, z)
#' icm_multb_test(mod_glm, B = 99)
#'
#' @export
icm_multb_test <- function(rObj, wmat = NULL, B = 999, Kern = "Gauss",
                           Zker = NULL, Zp = NULL) {
  if (inherits(rObj, "icm_nlmreg_fit")) {
    U <- stats::residuals(rObj)
    Zker_default <- if (is.null(rObj$Z)) {
      stop("Nonlinear ICM fits must contain the original conditioning variables in 'Z'.")
    } else {
      as.matrix(rObj$Z)
    }
    Zp_default <- infl.icm_nonlinear(rObj)$Gmat
  } else if (inherits(rObj, "ICM")) {
    U <- stats::residuals(rObj)
    Zker_default <- if (!is.null(rObj$effective_instruments)) {
      as.matrix(rObj$effective_instruments)
    } else if (!is.null(rObj$Zhat)) {
      as.matrix(rObj$Zhat)
    } else {
      stop("Linear ICM fits must contain stored effective instruments in 'Zhat'.")
    }
    Zp_default <- infl.icm_linear(rObj)$Gmat
  } else if (inherits(rObj, "ivreg")) {
    U <- stats::residuals(rObj)
    Zker_default <- if (is.null(rObj$Z)) {
      stats::model.matrix(rObj, component = "instruments")
    } else {
      as.matrix(rObj$Z)
    }
    Xiv <- stats::model.matrix(rObj, component = "regressors")
    Ziv <- stats::model.matrix(rObj, component = "instruments")
    Zp_default <- Ziv %*%
      safe_solve(crossprod(Ziv), "The IV multiplier-bootstrap instrument cross-product matrix") %*%
      crossprod(Ziv, Xiv)
  } else if (inherits(rObj, "glm")) {
    infl.obj <- glm_influence_blocks(mod = rObj)
    U <- infl.obj$y - rObj$fitted.values
    Zker_default <- if (is.null(rObj$Z)) infl.obj$X else as.matrix(rObj$Z)
    Zp_default <- infl.obj$G_X_theta
  } else if (inherits(rObj, "lm")) {
    if (is.null(rObj$y) || is.null(rObj$x)) {
      stop("For 'lm' objects, refit with x = TRUE and y = TRUE.")
    }
    U <- stats::residuals(rObj)
    X <- rObj$x
    Zker_default <- if (is.null(rObj$Z)) X[, colnames(X) != "(Intercept)", drop = FALSE] else as.matrix(rObj$Z)
    Zp_default <- infl.lm(rObj)$Gmat
  } else {
    stop("Unsupported 'rObj' class. Use an 'lm', 'ivreg', or 'glm' object.")
  }

  Zker <- if (is.null(Zker)) as.matrix(Zker_default) else as.matrix(Zker)
  Zp <- if (is.null(Zp)) as.matrix(Zp_default) else as.matrix(Zp)

  n <- length(U)
  if (nrow(Zker) != n || nrow(Zp) != n) {
    stop("Kernel and projection matrices must have one row per observation.")
  }

  if (is.null(wmat)) {
    wmat <- wmat.mammen(n, B = B, seed = 0)
  } else {
    wmat <- as.matrix(wmat)
    if (nrow(wmat) != n) {
      stop("'wmat' must have one row per observation.")
    }
    B <- ncol(wmat)
  }

  Ker <- Kern.fun(Zker, Kern = Kern) / n
  diag(Ker) <- 0.0
  Pz <- Zp %*% safe_solve(crossprod(Zp), "The multiplier-bootstrap projection matrix") %*% t(Zp)
  Ker.p <- crossprod(diag(n) - Pz, Ker %*% (diag(n) - Pz))

  Rn.fun <- function(b = NULL) {
    if (!is.null(b)) {
      tmp <- c(wmat[, b] * U)
      return(c(crossprod(tmp, Ker.p %*% tmp)))
    }
    c(crossprod(U, Ker.p %*% U))
  }

  Tn0 <- Rn.fun()
  Tns <- vapply(seq_len(B), Rn.fun, numeric(1))

  ans <- list(
    statistic = Tn0,
    p.value = (1 + sum(Tns > Tn0)) / (1 + B),
    kernel = Kern,
    B = B
  )
  class(ans) <- c("icm_multb_test_result", "icm_test_result")
  ans
}
#===============================================================================#


#===============================================================================
#' GLM Score and Influence Function Blocks
#'
#' Internal helper for building the score, Fisher-information, and
#' observation-level influence blocks of a fitted \code{glm}.
#'
#' @param mod A fitted \code{"glm"} object.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{X}}{Model matrix.}
#'   \item{\code{y}}{Response vector.}
#'   \item{\code{G_X_theta}}{Per-observation gradient block.}
#'   \item{\code{score_i}}{Per-observation score contributions.}
#'   \item{\code{fisher}}{Estimated Fisher information matrix.}
#'   \item{\code{fisher_inv}}{Inverse of \code{fisher}.}
#'   \item{\code{influence_mat}}{Observation-level influence matrix.}
#' }
#'
#' @keywords internal
#' @noRd
glm_influence_blocks <- function(mod) {
  if (!inherits(mod, "glm")) {
    stop("mod must be a glm() fit")
  }

  mf <- tryCatch(model.frame(mod), error = function(e) NULL)
  X <- model.matrix(mod)
  n <- nrow(X)

  y <- if (!is.null(mod$y)) {
    mod$y
  } else {
    if (is.null(mf)) {
      stop("Cannot find response; refit with y = TRUE or keep the model frame.")
    }
    stats::model.response(mf)
  }

  fam <- mod$family
  mu <- mod$fitted.values
  eta <- mod$linear.predictors
  wts <- if (!is.null(mod$prior.weights)) mod$prior.weights else rep(1, length(mu))
  phi <- summary(mod)$dispersion

  Vmu <- fam$variance(mu)
  dmu_deta <- fam$mu.eta(eta)
  G_X_theta <- X * dmu_deta

  scale_i <- wts * (y - mu) * dmu_deta / (phi * Vmu)
  score_i <- X * scale_i

  W_i <- wts * (dmu_deta^2) / (phi * Vmu)
  WX <- X * W_i
  fisher <- crossprod(X, WX) / n
  fisher_inv <- safe_solve(fisher, "The GLM Fisher information matrix")
  influence_mat <- score_i %*% fisher_inv

  list(
    X = X,
    y = y,
    G_X_theta = G_X_theta,
    score_i = score_i,
    fisher = fisher,
    fisher_inv = fisher_inv,
    influence_mat = influence_mat
  )
}
#===============================================================================#


#===============================================================================#
#' GLM Score and Influence Function Toolkit
#'
#' Internal helper for extracting per-observation score, gradient, and
#' influence-function quantities from a fitted \code{glm} model.
#'
#' @param mod A fitted \code{"glm"} object, typically created by
#'   \code{stats::glm()}. The response \code{y} must be recoverable either from
#'   \code{mod$y} (if \code{y = TRUE} at fitting) or from the model frame.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{Gmat}}{Numeric matrix of dimension \eqn{n \times p_\theta}
#'     containing the gradient \eqn{\partial U(X; \theta) / \partial \theta'}
#'     evaluated at the fitted parameter \eqn{\theta}.}
#'   \item{\code{IF_mat}}{Numeric matrix of dimension \eqn{n \times p_\theta}
#'     containing the influence function of the estimator of \eqn{\theta}. The
#'     covariance estimator for \eqn{\theta} is \code{crossprod(IF_mat) / n}.}
#' }
#'
#' @examples
#' set.seed(12); n <- 8
#' X <- rnorm(n)
#' Y <- as.numeric(X > rlogis(n))  # simple binary response
#' mod <- stats::glm(Y ~ X, family = binomial(link = "logit"), x = TRUE, y = TRUE)
#' infl.glm(mod)
#'
#' @keywords internal
#' @noRd
infl.glm <- function(mod) {
  blocks <- glm_influence_blocks(mod)
  list(
    Gmat = blocks$G_X_theta,
    IF_mat = blocks$influence_mat
  )
}
#===============================================================================


#===============================================================================
#' OLS Score and Influence Function Toolkit
#'
#' Internal helper for extracting per-observation gradient and influence
#' function from a fitted \code{lm} model.
#'
#' @param mod A fitted \code{"lm"} object, typically created by
#'   \code{stats::lm()}.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{Gmat}}{Numeric matrix of dimension \eqn{n \times p_\theta}
#'     containing \eqn{-\partial U(X; \theta) / \partial \theta'} for the
#'     regression residuals \eqn{U = Y - X\theta}, evaluated at \eqn{\hat\theta}.
#'     For OLS this is simply the regressor matrix \eqn{X}.}
#'   \item{\code{IF_mat}}{Numeric matrix of dimension \eqn{n \times p_\theta}
#'     containing the influence function of the OLS estimator \eqn{\hat\theta}.
#'     The covariance estimator for \eqn{\hat\theta} is
#'     \code{crossprod(IF_mat) / n}.}
#' }
#'
#' @examples
#' set.seed(123)
#' n <- 20
#' X <- rnorm(n)
#' Y <- 1 + 2 * X + rnorm(n)
#' mod <- lm(Y ~ X)
#' infl.lm(mod)
#'
#' @keywords internal
#' @noRd
infl.lm <- function(mod) {
  if (!inherits(mod, "lm")) stop("mod must be an 'lm' fit")

  X <- stats::model.matrix(mod)
  n <- nrow(X)
  p <- ncol(X)

  # residuals U_i = Y_i - X_i'β̂
  U <- stats::residuals(mod)

  # By convention: Gmat = -∂U/∂β' = X   (since ∂U/∂β' = -X)
  Gmat <- X

  # Score contributions for moment E[X U] = 0: s_i = X_i U_i
  S <- X * U   # n x p

  # A = (X'X / n)^(-1)
  XtX_n <- crossprod(X) / n
  A <- safe_solve(XtX_n, "The OLS influence-function cross-product matrix")

  # Influence functions IF_i = (1/√n) A X_i U_i
  # Row-wise form: IF_mat = (S %*% t(A)) / sqrt(n)
  IF_mat <- S %*% t(A) / sqrt(n)

  list(
    Gmat   = Gmat,    # n x p, = -∂U/∂β'
    IF_mat = IF_mat   # n x p
  )
}
#===============================================================================


#===============================================================================
#' 2SLS / IV Gradient and Influence Function Toolkit (ivreg)
#'
#' Internal helper for computing per-observation gradient and influence
#' functions for a linear IV / two-stage least squares estimator fitted by
#' \code{ivreg::ivreg()}.
#'
#' @param mod A fitted \code{"ivreg"} object from the \code{ivreg} package.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{Gmat}}{Numeric matrix \eqn{n \times p_\theta} containing
#'     \eqn{-\partial U(X; \theta) / \partial \theta'} with residuals
#'     \eqn{U = Y - X\theta}. For linear IV/2SLS this is the regressor matrix
#'     \eqn{X}.}
#'   \item{\code{IF_mat}}{Numeric matrix \eqn{n \times p_\theta} containing
#'     the influence function of the 2SLS estimator \eqn{\hat\theta}. The
#'     covariance estimator for \eqn{\hat\theta} is
#'     \code{crossprod(IF_mat) / n}.}
#' }
#'
#' @examples
#' \dontrun{
#'   # Requires the ivreg package
#'   library(ivreg)
#'   set.seed(123)
#'   n <- 100
#'   Z1 <- rnorm(n); Z2 <- rnorm(n)
#'   X1 <- Z1 + 0.5 * Z2 + rnorm(n)  # endogenous
#'   X0 <- rnorm(n)                  # exogenous
#'   Y  <- 1 + 2 * X1 + 0.5 * X0 + rnorm(n)
#'
#'   mod_iv <- ivreg(Y ~ X1 + X0 | Z1 + Z2 + X0)
#'   infl.ivreg(mod_iv)
#' }
#'
#' @keywords internal
#' @noRd
infl.ivreg <- function(mod) {
  if (!inherits(mod, "ivreg")) stop("mod must be an 'ivreg' fit")

  # Regressors and instruments matrices
  X <- stats::model.matrix(mod, component = "regressors")
  Z <- stats::model.matrix(mod, component = "instruments")

  n <- nrow(X)
  p <- ncol(X)

  if (nrow(Z) != n)
    stop("Regressor and instrument matrices must have the same number of rows")

  # Residuals: U = Y - X β̂
  U <- stats::residuals(mod)

  # Sanity: coef length = p
  beta <- stats::coef(mod)
  if (length(beta) != p)
    warning("Length of coef(mod) != number of regressors; check model specification.")

  # By convention: Gmat = -∂U/∂β' = X  (since ∂U/∂β' = -X)
  Gmat <- X

  # Moment contributions: m_i = Z_i U_i  (n x q)
  M <- Z * U

  # G_hat = E[ZX'] ≈ (1/n) Z' X   (q x p)
  G_hat <- crossprod(Z, X) / n

  # W_hat = (E[ZZ'])^(-1) ≈ (Z'Z / n)^(-1)  (q x q)
  W_hat <- safe_solve(crossprod(Z) / n, "The IV influence-function instrument cross-product matrix")

  # A_hat = (G' W G)^(-1)  (p x p)
  A_hat <- safe_solve(t(G_hat) %*% W_hat %*% G_hat,
                      "The IV influence-function sandwich bread matrix")

  # Row-wise: IF_i' = (A_hat G_hat' W_hat m_i)' / √n
  # Matrix form: IF_mat = M %*% (W_hat %*% G_hat %*% A_hat) / sqrt(n)
  B <- W_hat %*% G_hat %*% A_hat   # q x p
  IF_mat <- M %*% B / sqrt(n)     # n x p

  list(
    Gmat   = Gmat,   # n x p, = -∂U/∂β'
    IF_mat = IF_mat  # n x p
  )
}
#===============================================================================


#===============================================================================
#' Nonlinear ICM Gradient and Influence Function Toolkit
#'
#' Internal helper for retrieving per-observation gradient and influence
#' functions from fitted nonlinear ICM estimators.
#'
#' @keywords internal
#' @noRd
infl.icm_nonlinear <- function(mod) {
  if (!inherits(mod, "icm_nlmreg_fit")) stop("mod must be a nonlinear ICM fit")
  if (is.null(mod$Gmat) || is.null(mod$IF_mat)) {
    stop("Nonlinear ICM fits must contain stored 'Gmat' and 'IF_mat' components.")
  }

  list(
    Gmat = as.matrix(mod$Gmat),
    IF_mat = as.matrix(mod$IF_mat)
  )
}
#===============================================================================


#===============================================================================
#' Linear ICM-IV Gradient and Influence Function Toolkit
#'
#' Internal helper for computing per-observation gradient and influence
#' functions for fitted linear ICM estimators using their stored effective
#' instruments.
#'
#' @keywords internal
#' @noRd
infl.icm_linear <- function(mod) {
  if (!inherits(mod, "ICM")) stop("mod must be a linear ICM fit")
  if (is.null(mod$effective_instruments) && is.null(mod$Zhat)) {
    stop("Linear ICM fits must contain stored effective instruments in 'Zhat'.")
  }

  X <- if (!is.null(mod$icm_regressors)) {
    as.matrix(mod$icm_regressors)
  } else if (is.list(mod$x) && !is.null(mod$x$regressors)) {
    as.matrix(mod$x$regressors)
  } else {
    as.matrix(mod$x)
  }
  Zhat <- if (!is.null(mod$effective_instruments)) {
    as.matrix(mod$effective_instruments)
  } else {
    as.matrix(mod$Zhat)
  }
  U <- stats::residuals(mod)
  n <- nrow(X)

  if (nrow(Zhat) != n) {
    stop("Regressor and effective-instrument matrices must have the same number of rows.")
  }

  M <- Zhat * U
  G_hat <- crossprod(Zhat, X) / n
  W_hat <- safe_solve(crossprod(Zhat) / n,
                      "The linear ICM effective-instrument cross-product matrix")
  A_hat <- safe_solve(t(G_hat) %*% W_hat %*% G_hat,
                      "The linear ICM influence-function sandwich bread matrix")
  B <- W_hat %*% G_hat %*% A_hat

  list(
    Gmat = X,
    IF_mat = M %*% B / sqrt(n)
  )
}
#===============================================================================



#==========================================================================================>
#' Bootstrap-Based ICM Specification Test for Linear Models
#'
#' \code{icm_lmb_test} conducts a bootstrap-based integrated conditional moment
#' (ICM) specification test for linear models.
#'
#' @param reg.Obj A fitted linear-model object. Supported classes include:
#'   \itemize{
#'     \item \code{"lm"} objects fitted by [stats::lm()].
#'     \item \code{"ivreg"} objects fitted by \code{ivreg::ivreg()}.
#'     \item ICM linear regression fits returned by [icm_lmreg1.fit()].
#'     \item k-class IV fits returned by [kClassIVreg.fit()].
#'   }
#' @param Kern Character string specifying the kernel used to build the ICM
#'   test statistic.
#' @param B Number of wild-bootstrap draws. Defaults to \code{199}.
#' @param wmat Optional \eqn{n \times B} matrix of wild-bootstrap weights
#'   supplied by the user.
#' @param cl Optional number of child processes passed to
#'   \code{pbapply::pbsapply()}.
#' @param cluster Optional vector of length \eqn{n} with cluster identifiers for
#'   cluster-robust wild bootstrap weights.
#'
#' @details
#' The function computes an ICM quadratic-form statistic from the residuals of
#' the fitted model and obtains a p-value by wild bootstrap. Depending on the
#' class of \code{reg.Obj}, the bootstrap refit step uses the corresponding
#' linear estimator. For intercept-only \code{"lm"} objects, users may supply
#' an instrument matrix as \code{reg.Obj$Z} to perform a mean-independence test.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{statistic}}{Observed ICM test statistic.}
#'   \item{\code{p.value}}{Wild-bootstrap p-value.}
#' }
#'
#' @importFrom ivreg ivreg
#' @importFrom stats coef lm
#'
#' @examples
#' ## Generate data and run ICM regression
#' n=100; set.seed(12); X = rnorm(n); er = rnorm(n)
#' Y1=X+er/sqrt(1+X^2); Y2=X+abs(X)+er/sqrt(1+X^2)
#' icm_lmb_test(icm_lmreg1.fit(Y1,X,X)) #null
#' icm_lmb_test(icm_lmreg1.fit(Y2,X,X)) #alternative
#'
#' ## Mean-independence test with an intercept-only model
#' U <- rnorm(n)
#' Z <- matrix(rnorm(n), n, 1)
#' mod0 <- lm(U ~ 1, x = TRUE, y = TRUE)
#' mod0$Z <- Z
#' icm_lmb_test(mod0, B = 99)
#'
#' @export

icm_lmb_test<- function(reg.Obj,Kern="Euclid",B=199,wmat=NULL,cl=NULL,cluster=NULL){
  estimator_weights <- if (!is.null(reg.Obj$estimator_weights)) {
    reg.Obj$estimator_weights
  } else {
    reg.Obj$weights
  }

  if (inherits(reg.Obj, "ICM")) {
    #check if the regression object contains y, x, and z used.
    ifelse(is.null(reg.Obj$y) & is.null(reg.Obj$Zhat), stop("reg.Obj needs to contain x, y, and Zhat."), 1)
    Zhat <- if (!is.null(reg.Obj$effective_instruments)) {
      as.matrix(reg.Obj$effective_instruments)
    } else {
      as.matrix(reg.Obj$Zhat)
    }
    if (inherits(reg.Obj, "icm_lmreg0_fit") || inherits(reg.Obj, "mmd_reg0_fit")) {
      X=as.matrix(reg.Obj$x)
      regfn=function(Y,X,Z){
        beta <- c(
          safe_solve(
            crossprod(Z, X),
            "The bootstrap linear ICM projected normal-equations matrix"
          ) %*% crossprod(Z, Y)
        )
        list(
          coefficients = beta,
          residuals = c(Y - X %*% beta),
          fitted.values = c(X %*% beta)
        )
      }
    } else {
      if (is.list(reg.Obj$x) && !is.null(reg.Obj$x$regressors)) {
        X=reg.Obj$x$regressors[,-1, drop = FALSE]
      } else if (!is.null(reg.Obj$icm_regressors)) {
        X=as.matrix(reg.Obj$icm_regressors)[,-1, drop = FALSE]
      } else {
        X=as.matrix(reg.Obj$x)[,-1, drop = FALSE]
      }
      Zhat <- Zhat[, -1, drop = FALSE]
      regfn=function(Y,X,Z){ivreg::ivreg(Y~as.matrix(X)|as.matrix(Z), x=TRUE,
                                         weights = estimator_weights)}
    }
    Z=Zhat
    Y=reg.Obj$y
    Ker=reg.Obj$Mz
  } else if (inherits(reg.Obj, "KClass")) {
    #check if the regression object contains y, x, and z used.
    ifelse(is.null(reg.Obj$y)&is.null(reg.Obj$x$regressors)&is.null(reg.Obj$Z),stop("reg.Obj needs to contain x and y."),1)
    regfn=function(Y,X,Z){kClassIVreg.fit(Y,X,Z,method = class(reg.Obj)[3],
                                          weights = estimator_weights)}
    X=reg.Obj$x$regressors[,-1]; Z=reg.Obj$Z
    Y=reg.Obj$y; Ker=Kern.fun(Z,Kern = Kern)
  } else if(length(class(reg.Obj))==1){ #for OLS
    if(inherits(reg.Obj,"lm")){
      #check if the regression object contains y and x used.
      ifelse(is.null(reg.Obj$y)&is.null(reg.Obj$x),stop("reg.Obj needs to contain x and y."),1)
      Y=reg.Obj$y
      X=reg.Obj$x[,-1, drop = FALSE]
      if (ncol(X) == 0L) {
        if (is.null(reg.Obj$Z)) {
          stop("For intercept-only 'lm' objects, instruments must be supplied as reg.Obj$Z.")
        }
        Z <- as.matrix(reg.Obj$Z)
        regfn <- function(Y, X, Z) {
          mod <- stats::lm(Y ~ 1, x = TRUE, y = TRUE)
          mod$Z <- Z
          mod
        }
        Ker <- Kern.fun(Z, Kern = Kern)
      } else {
        regfn=function(Y,X,Z){stats::lm(Y~X)}
        Ker=Kern.fun(X,Kern = Kern)
      }
    }
  } else if(inherits(reg.Obj,"ivreg")){
    #check if the regression object contains y, x, and z used.
    ifelse(is.null(reg.Obj$y)&is.null(reg.Obj$x),stop("reg.Obj needs to contain x, y, and z."),1)
    regfn=function(Y,X,Z){ivreg::ivreg(Y~as.matrix(X)|as.matrix(Z),
                                       weights = estimator_weights)}
    X=reg.Obj$x$regressors[,-1]; Z=reg.Obj$x$instruments[,-1]
    Y=reg.Obj$y; Ker=Kern.fun(Z,Kern = Kern)
  }

  has_intercept <- !inherits(reg.Obj, "icm_lmreg0_fit") && !inherits(reg.Obj, "mmd_reg0_fit")
  k = length(stats::coef(reg.Obj)) - as.integer(has_intercept); n = length(Y)
  Tn_o = c(t(reg.Obj$residuals)%*%Ker%*%reg.Obj$residuals/(n-1))

  if(is.null(wmat)){wmat = wmat.mammen(n=n,B=B,seed = n,cluster=cluster)}

  fn<- function(j){
    tryCatch(
      expr = {
        Ystar = reg.Obj$fitted.values + sqrt(n/(n-k-1))*reg.Obj$residuals*wmat[,j]
        reg.ObjStar=regfn(Ystar,X,Z)
        res=c(t(reg.ObjStar$residuals)%*%Ker%*%reg.ObjStar$residuals/(n-1))
        return(res)
      },
      error = function(e){return(NA)},
      warning = function(w){return(NULL)},
      finally = { }
    )#end tryCatch
  }
  if(!is.na(Tn_o)){
    if(is.null(cl)){Tn_boot=sapply(1:B,fn)}else{Tn_boot=pbapply::pbsapply(1:B,fn,cl=cl)}
    ans=list(
      statistic=Tn_o,
      p.value=mean(Tn_boot[!is.na(Tn_boot)] > Tn_o),
      kernel=Kern,
      B=B
    )
  }else{
    ans=list(statistic=Tn_o,p.value=NA, kernel=Kern, B=B)
  }
  class(ans)=c("icm_lmb_test_result","icm_test_result")
  return(ans)
}
#==========================================================================================>
