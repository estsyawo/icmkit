#==========================================================================================>
#' Safe Matrix Inversion with Informative Errors
#'
#' Internal helper that attempts to invert a matrix and raises a clearer error
#' when the matrix is singular or nearly singular.
#'
#' @param mat Numeric matrix to invert.
#' @param context Character string describing the matrix being inverted.
#' @param tol Numerical tolerance used to flag near-singularity.
#'
#' @return The inverse of \code{mat}.
#' @keywords internal
#' @noRd
safe_solve <- function(mat, context, tol = sqrt(.Machine$double.eps)) {
  mat <- as.matrix(mat)

  inv <- tryCatch(
    solve(mat),
    error = function(e) NULL
  )

  if (!is.null(inv)) {
    return(inv)
  }

  ev <- tryCatch(
    eigen(mat, symmetric = isSymmetric(mat), only.values = TRUE)$values,
    error = function(e) NULL
  )

  if (!is.null(ev) && min(abs(ev)) < tol) {
    stop(
      context,
      " is singular or nearly singular. ",
      "This can happen with collinear regressors, weak instruments, ",
      "or a nearly flat objective."
    )
  }

  stop(context, " could not be inverted.")
}
#==========================================================================================>


#==========================================================================================>
#' Center Matrix Columns
#'
#' Internal helper that mean-centers each column of a matrix.
#'
#' @param mat Numeric matrix-like object.
#'
#' @return A numeric matrix with centered columns.
#' @keywords internal
#' @noRd
center_columns <- function(mat) {
  mat <- as.matrix(mat)
  scale(mat, center = TRUE, scale = FALSE)
}
#==========================================================================================>


#==========================================================================================>
#' Extract Response and Regressor Matrix from a Formula
#'
#' Internal helper for formula-based regression wrappers.
#'
#' @param formula A two-sided model formula.
#' @param data A data frame.
#'
#' @return A list containing the model frame, response, and regressor matrix
#'   without the intercept column.
#' @keywords internal
#' @noRd
parse_regression_formula <- function(formula, data) {
  mf <- stats::model.frame(formula = formula, data = data)
  y <- stats::model.response(mf)
  Xfull <- stats::model.matrix(object = formula, data = mf)
  X <- Xfull[, colnames(Xfull) != "(Intercept)", drop = FALSE]
  list(model_frame = mf, y = y, X = X)
}
#==========================================================================================>


#==========================================================================================>
#' Resolve an Optional Matrix Specification
#'
#' Internal helper that converts formulas, data frames, and vectors into a
#' numeric matrix.
#'
#' @param spec Optional matrix specification.
#' @param data A data frame.
#' @param n Expected number of rows.
#' @param default Default matrix used when \code{spec} is \code{NULL}.
#' @param name Name used in error messages.
#'
#' @return A numeric matrix with \code{n} rows.
#' @keywords internal
#' @noRd
resolve_matrix_spec <- function(spec, data, n, default = NULL, name = "specification") {
  if (is.null(spec)) {
    out <- default
  } else if (inherits(spec, "formula")) {
    if (length(spec) != 2L) {
      stop("'", name, "' must be a one-sided formula such as ~ z1 + z2.")
    }
    out <- stats::model.matrix(object = spec, data = data)
  } else if (is.data.frame(spec)) {
    out <- data.matrix(spec)
  } else {
    out <- as.matrix(spec)
  }

  out <- as.matrix(out)
  if (nrow(out) != n) {
    stop("'", name, "' must have one row per observation.")
  }
  out
}
#==========================================================================================>


#==========================================================================================>
#' Resolve an Optional Vector Specification
#'
#' Internal helper that converts a column name or vector into an observation
#' level vector.
#'
#' @param spec Optional vector specification.
#' @param data A data frame.
#' @param n Expected length.
#' @param name Name used in error messages.
#'
#' @return A vector of length \code{n}, or \code{NULL}.
#' @keywords internal
#' @noRd
resolve_vector_spec <- function(spec, data, n, name = "specification") {
  if (is.null(spec)) {
    return(NULL)
  }

  out <- if (is.character(spec) && length(spec) == 1L) {
    if (!spec %in% names(data)) {
      stop("Column '", spec, "' referenced by '", name, "' was not found in 'data'.")
    }
    data[[spec]]
  } else {
    spec
  }

  if (length(out) != n) {
    stop("'", name, "' must have length equal to the number of observations.")
  }
  out
}
#==========================================================================================>


#==========================================================================================>
#' Attach Friendly Names to Coefficients and Covariance Components
#'
#' Internal helper for wrapper functions that relabel coefficient-bearing
#' components of fitted objects.
#'
#' @param obj A fitted object.
#' @param coef_names Character vector of coefficient names.
#'
#' @return The updated fitted object.
#' @keywords internal
#' @noRd
apply_coef_names <- function(obj, coef_names) {
  if (!is.null(obj$coefficients) && length(obj$coefficients) == length(coef_names)) {
    names(obj$coefficients) <- coef_names
  }
  if (!is.null(obj$vcovHC) && identical(dim(obj$vcovHC), c(length(coef_names), length(coef_names)))) {
    rownames(obj$vcovHC) <- coef_names
    colnames(obj$vcovHC) <- coef_names
  }
  if (!is.null(obj$HC_Std.Err) && length(obj$HC_Std.Err) == length(coef_names)) {
    names(obj$HC_Std.Err) <- coef_names
  }
  obj
}
#==========================================================================================>


#==========================================================================================>
#' MMD Regression
#'
#' \code{mmd_reg0.fit} runs a linear minimum mean dependence (MMD) regression.
#' This \code{0} variant mean-centres \code{Y} and each column of \code{X}
#' before estimation and does not estimate an intercept term.
#'
#' @param Y outcome variable
#' @param X matrix of covariates.
#' @param Z matrix of instruments. Defaults to \code{X}.
#' @param precomputed Logical indicating whether \code{Z} is already an
#'   \eqn{n \times n} distance matrix.
#' @return an IV regression object which also contains coefficients, standard errors, etc. The
#' standard errors are computed based on a U-Statistics characterisation of the influence function
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' @importFrom stats dist
#'
#' @examples
#' ## Generate data and run MMD regression
#' n=200; set.seed(12); X = rnorm(n); er = rchisq(n,df=1)-1; Z=X; X=scale(abs(X))+er/sqrt(2)
#' Y=X+er
#' reg = mmd_reg0.fit(Y,X,Z) #run regression
#' ## MMD coefficients, standard errors, and t-statistics
#' reg$MMD_coefficients; reg$MMD_SE; reg$MMD_tstat
#' @export

mmd_reg0.fit = function(Y,X,Z=X,precomputed=FALSE){
  YY = Y - mean(Y);XX = center_columns(X); X = as.matrix(X)
  if (is.null(colnames(XX))) {
    colnames(XX) <- paste0("x", seq_len(ncol(XX)))
  }
  n = length(Y)
  Z = as.matrix(Z)
  if (precomputed) {
    if (!all(dim(Z) == c(n, n))) {
      stop("When 'precomputed = TRUE', 'Z' must be an n x n distance matrix.")
    }
    if (!isSymmetric(Z)) {
      stop("When 'precomputed = TRUE', 'Z' must be symmetric.")
    }
    Mz = Z
  } else {
    if (nrow(Z) != n) {
      stop("When 'precomputed = FALSE', 'Z' must have one row per observation.")
    }
    Mz = as.matrix(dist(Z))
  }

  Zhat = Mz %*% X / n
  colnames(Zhat) <- colnames(XX)
  Zhat = Zhat*n/(n-1) #U-statistic correction
  G <- crossprod(Zhat, XX)
  g <- crossprod(Zhat, YY)
  beta_hat <- c(
    safe_solve(
      G,
      "The MMD projected normal-equations matrix"
    ) %*% g
  )
  names(beta_hat) <- colnames(XX)

  obj <- list(
    coefficients = beta_hat,
    residuals = c(YY - XX %*% beta_hat),
    fitted.values = c(XX %*% beta_hat),
    x = XX,
    y = YY,
    instruments = Zhat,
    Zhat = Zhat,
    effective_instruments = Zhat,
    rank = qr(XX)$rank,
    df.residual = n - qr(XX)$rank
  )
  class(obj) <- "ivreg"
  Hess = crossprod(XX, Mz %*% XX)/(n * (n - 1))
  HP = center_columns(Mz %*% XX/(n - 1))
  Omg = crossprod(HP * c(obj$residuals))/n
  Hessinv = safe_solve(Hess, "The MMD regression Hessian")
  VC = crossprod(Hessinv, Omg %*% Hessinv)/n
  obj$vcovHC = VC
  obj$HC_Std.Err = sqrt(diag(obj$vcovHC))
  obj$MMD_VC = VC; obj$MMD_SE = obj$HC_Std.Err; obj$MMD_coefficients=obj$coefficients
  obj$MMD_tstat=obj$MMD_coefficients/obj$MMD_SE; obj$MMD_Zm=Mz; obj$Mz=Mz
  obj$MMD_Z=Z;class(obj)=c("mmd_reg0_fit","MMD",class(obj))
  obj
}
#==========================================================================================>


#==========================================================================================>
#' MMD Regression
#'
#' User-friendly wrapper around [mmd_reg0.fit()] that accepts a formula and data
#' frame. This \code{0} variant mean-centres the outcome and covariates before
#' estimation and does not report an intercept estimate.
#'
#' @param formula A two-sided regression formula.
#' @param data A data frame containing the variables in \code{formula}.
#' @param instruments Optional instrument specification. This can be \code{NULL},
#'   a one-sided formula, matrix, vector, or data frame. If omitted, the
#'   regressor matrix is used.
#' @param precomputed Logical indicating whether \code{instruments} is already
#'   an \eqn{n \times n} distance matrix.
#'
#' @return The return value of [mmd_reg0.fit()].
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' @examples
#' ## Synthetic example
#' set.seed(123)
#' dat <- data.frame(
#'   z = rnorm(20)
#' )
#' dat$x <- dat$z + rnorm(20, sd = 0.2)
#' dat$y <- 1 + 1.5 * dat$x + rnorm(20, sd = 0.3)
#' mmd_reg0(y ~ x, data = dat, instruments = ~ z)
#'
#' ## Empirical example
#' if (requireNamespace("ivreg", quietly = TRUE)) {
#'   data("CigaretteDemand", package = "ivreg")
#'
#'   m_iv <- ivreg::ivreg(
#'     log(packs) ~ log(rprice) + log(rincome) |
#'       salestax + log(rincome),
#'     data = CigaretteDemand,
#'     x = TRUE,
#'     y = TRUE
#'   )
#'
#'   m_mmd <- mmd_reg0(
#'     log(packs) ~ log(rprice) + log(rincome),
#'     data = CigaretteDemand,
#'     instruments = ~ salestax + log(rincome)
#'   )
#'
#'   summary(m_iv)
#'   summary(m_mmd)
#' }
#'
#' @export
mmd_reg0 = function(formula, data, instruments = NULL, precomputed = FALSE) {
  parsed <- parse_regression_formula(formula, data)
  Z <- if (precomputed) {
    resolve_matrix_spec(instruments, data, n = nrow(parsed$X), name = "instruments")
  } else {
    resolve_matrix_spec(instruments, data, n = nrow(parsed$X), default = parsed$X, name = "instruments")
  }

  obj <- mmd_reg0.fit(
    Y = parsed$y,
    X = parsed$X,
    Z = Z,
    precomputed = precomputed
  )
  coef_names <- colnames(parsed$X)
  obj <- apply_coef_names(obj, coef_names)
  if (!is.null(obj$MMD_coefficients) && length(obj$MMD_coefficients) == ncol(parsed$X)) {
    names(obj$MMD_coefficients) <- colnames(parsed$X)
  }
  if (!is.null(obj$MMD_SE) && length(obj$MMD_SE) == ncol(parsed$X)) {
    names(obj$MMD_SE) <- colnames(parsed$X)
  }
  if (!is.null(obj$MMD_tstat) && length(obj$MMD_tstat) == ncol(parsed$X)) {
    names(obj$MMD_tstat) <- colnames(parsed$X)
  }
  obj$call <- match.call()
  obj$formula <- formula
  obj$model <- parsed$model_frame
  obj$coef_names <- coef_names
  class(obj) <- c("mmd_reg0", class(obj))
  obj
}
#==========================================================================================>


#==========================================================================================>
#' MMD Regression with Intercept
#'
#' \code{mmd_reg1.fit} runs the Euclidean-kernel special case of
#' [icm_lmreg1.fit()]. This \code{1} variant augments \code{X} with a constant
#' and estimates the corresponding intercept term.
#'
#' @param Y outcome variable
#' @param X matrix of covariates.
#' @param Z matrix of instruments
#' @param weights a vector of length \eqn{n} of weights for observations
#' @param vctype type of sandwich covariance matrix (see \link[sandwich]{vcovHC})
#' @param precomputed Logical indicating whether \code{Z} is already an
#'   \eqn{n \times n} kernel matrix.
#' @param cluster vector of length \eqn{n} with cluster assignments of observations.
#' @param clus.est.type options are "A" and "B". "A" sets \eqn{K(Z_i,Z_j)=0}
#'   for \eqn{i,j} in the same cluster while option "B" only does so for
#'   \eqn{i=j}.
#'
#' @return The return value of [icm_lmreg1.fit()] with \code{Kern = "Euclid"}.
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' @examples
#' ## Synthetic example
#' set.seed(123)
#' n <- 20
#' z <- rnorm(n)
#' x <- z + rnorm(n, sd = 0.2)
#' y <- 1 + 1.5 * x + rnorm(n, sd = 0.3)
#' w <- runif(n, 0.5, 1.5)
#' g <- rep(1:4, each = 5)
#' mmd_reg1.fit(Y = y, X = x, Z = z, weights = w, cluster = g)
#'
#' ## Empirical example
#' if (requireNamespace("ivreg", quietly = TRUE)) {
#'   data("CigaretteDemand", package = "ivreg")
#'
#'   m_iv <- ivreg::ivreg(
#'     log(packs) ~ log(rprice) + log(rincome) |
#'       salestax + log(rincome),
#'     data = CigaretteDemand,
#'     x = TRUE,
#'     y = TRUE
#'   )
#'
#'   y <- m_iv$y
#'   x <- model.matrix(m_iv, component = "regressors")[, -1, drop = FALSE]
#'   z <- model.matrix(m_iv, component = "instruments")[, -1, drop = FALSE]
#'
#'   m_mmd <- mmd_reg1.fit(Y = y, X = x, Z = z)
#'
#'   summary(m_iv)
#'   summary(m_mmd)
#' }
#' @export
mmd_reg1.fit = function(Y, X, Z, weights = NULL, vctype = "HC0",
                        precomputed = FALSE, cluster = NULL,
                        clus.est.type = "A") {
  obj <- icm_lmreg1.fit(
    Y = Y,
    X = X,
    Z = Z,
    weights = weights,
    Kern = "Euclid",
    vctype = vctype,
    precomputed = precomputed,
    cluster = cluster,
    clus.est.type = clus.est.type
  )
  class(obj) <- c("mmd_reg1_fit", class(obj))
  obj
}
#==========================================================================================>


#==========================================================================================>
#' MMD Regression with Intercept
#'
#' User-friendly wrapper around [mmd_reg1.fit()] that accepts a formula and data
#' frame. This \code{1} variant includes a constant term in the regressor matrix
#' and reports an intercept estimate.
#'
#' @param formula A two-sided regression formula.
#' @param data A data frame containing the variables in \code{formula}.
#' @param instruments Optional instrument specification. This can be \code{NULL},
#'   a one-sided formula, matrix, vector, or data frame. If omitted, the
#'   regressor matrix is used.
#' @param weights Optional weights vector or a column name in \code{data}.
#' @param vctype Type of sandwich covariance matrix.
#' @param precomputed Logical indicating whether \code{instruments} is already
#'   an \eqn{n \times n} kernel matrix.
#' @param cluster Optional clustering vector or a column name in \code{data}.
#' @param clus.est.type Cluster handling type.
#'
#' @return The return value of [mmd_reg1.fit()].
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' @examples
#' ## Synthetic example
#' set.seed(123)
#' dat <- data.frame(
#'   z = rnorm(20),
#'   w = runif(20, 0.5, 1.5),
#'   g = rep(1:4, each = 5)
#' )
#' dat$x <- dat$z + rnorm(20, sd = 0.2)
#' dat$y <- 1 + 1.5 * dat$x + rnorm(20, sd = 0.3)
#' mmd_reg1(y ~ x, data = dat, instruments = ~ z, weights = "w", cluster = "g")
#'
#' ## Empirical example
#' if (requireNamespace("ivreg", quietly = TRUE)) {
#'   data("CigaretteDemand", package = "ivreg")
#'
#'   m_iv <- ivreg::ivreg(
#'     log(packs) ~ log(rprice) + log(rincome) |
#'       salestax + log(rincome),
#'     data = CigaretteDemand,
#'     x = TRUE,
#'     y = TRUE
#'   )
#'
#'   m_mmd <- mmd_reg1(
#'     log(packs) ~ log(rprice) + log(rincome),
#'     data = CigaretteDemand,
#'     instruments = ~ salestax + log(rincome)
#'   )
#'
#'   summary(m_iv)
#'   summary(m_mmd)
#' }
#'
#' @export
mmd_reg1 = function(formula, data, instruments = NULL, weights = NULL,
                    vctype = "HC0", precomputed = FALSE,
                    cluster = NULL, clus.est.type = "A") {
  parsed <- parse_regression_formula(formula, data)
  Z <- if (precomputed) {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), name = "instruments")
  } else {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), default = parsed$X, name = "instruments")
  }

  obj <- mmd_reg1.fit(
    Y = parsed$y,
    X = parsed$X,
    Z = Z,
    weights = resolve_vector_spec(weights, data, n = length(parsed$y), name = "weights"),
    vctype = vctype,
    precomputed = precomputed,
    cluster = resolve_vector_spec(cluster, data, n = length(parsed$y), name = "cluster"),
    clus.est.type = clus.est.type
  )
  coef_names <- c("(Intercept)", colnames(parsed$X))
  obj <- apply_coef_names(obj, coef_names)
  obj$call <- match.call()
  obj$formula <- formula
  obj$model <- parsed$model_frame
  obj$coef_names <- coef_names
  class(obj) <- c("mmd_reg1", class(obj))
  obj
}
#==========================================================================================>



#==========================================================================================>
#' Generic Linear Integrated Moment Regression
#'
#' \code{icm_lmreg0.fit} runs a generic linear integrated moment regression allowing for different
#' kernels. This \code{0} variant mean-centres \code{Y} and each column of
#' \code{X} before estimation and does not estimate an intercept term.
#'
#' @param Y outcome variable
#' @param X matrix of covariates.
#' @param Z matrix of instruments
#' @param Kern type of kernel. See Details for available kernels
#' @param vctype type of sandwich covariance matrix (see \link[sandwich]{vcovHC})
#' @param precomputed Logical indicating whether \code{Z} is already an
#'   \eqn{n \times n} kernel matrix.
#'
#' @details The \eqn{(i,j)}'th elements of available kernel methods are
#' \describe{
#' \item{"Euclid"}{Euclidean distance between two vectors: ||Z_i-Z_j||}
#' \item{"Gauss.W"}{The weighted Gaussian kernel:
#'   \eqn{\exp[-0.5 (Z_i - Z_j)' V^{-1} (Z_i - Z_j)]} where \eqn{V} is the variance matrix of \eqn{Z}.}
#' \item{"Gauss"}{The unweighted Gaussian kernel: exp(-||Z_i-Z_j||^2)}
#' \item{"DL"}{The kernel of Dominguez & Lobato 2004: \eqn{1/n\sum{l=1}^n I(Z_i\le Z_l)I(Z_j\le Z_l)}}
#' \item{"Esc6"}{The projected version of the DL in Escanciano 2006.}
#' \item{"WMD"}{The kernel used in Antoine & Lavergne 2014. See page 60 of paper.}
#' \item{"WMDF"}{The Fuller (1977)-like modification of the kernel in Antoine & Lavergne 2014. See page 64 of paper.}
#' }
#'
#' @return an IV regression object which also contains coefficients, standard errors, etc.
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' @importFrom stats dist
#' @importFrom sandwich vcovHC
#' @importFrom ivreg ivreg
#'
#' @examples
#' ## Generate data and run MMD regression
#' n=200; set.seed(12); X = rnorm(n); er = (rchisq(n,df=1)-1)/sqrt(2); Z=X
#' X=scale(abs(X))+er/sqrt(2); Y=X+er
#' summary(icm_lmreg0.fit(Y=Y,X=X,Z=Z))
#' summary(ivreg::ivreg(formula = Y ~ X | Z)) #compare to conventional IV regression
#' @export

icm_lmreg0.fit = function(Y,X,Z,Kern="Euclid",vctype="HC3",precomputed=FALSE){
  YY = Y - mean(Y);XX = center_columns(X); n = length(Y)
  if (is.null(colnames(XX))) {
    colnames(XX) <- paste0("x", seq_len(ncol(XX)))
  }
  Z = as.matrix(Z)
  if (precomputed) {
    if (!all(dim(Z) == c(n, n))) {
      stop("When 'precomputed = TRUE', 'Z' must be an n x n kernel matrix.")
    }
    if (!isSymmetric(Z)) {
      stop("When 'precomputed = TRUE', 'Z' must be symmetric.")
    }
    Mz = Z
  } else {
    if (nrow(Z) != n) {
      stop("When 'precomputed = FALSE', 'Z' must have one row per observation.")
    }
    Mz = Kern.fun.0(Z, Kern = Kern, X = XX, Y = YY)
  }
  Zhat = Mz%*%XX/(n-1)
  colnames(Zhat) <- colnames(XX)
  G <- crossprod(Zhat, XX)
  g <- crossprod(Zhat, YY)
  beta_hat <- c(
    safe_solve(
      G,
      "The linear ICM projected normal-equations matrix"
    ) %*% g
  )
  names(beta_hat) <- colnames(XX)

  obj <- list(
    coefficients = beta_hat,
    residuals = c(YY - XX %*% beta_hat),
    fitted.values = c(XX %*% beta_hat),
    x = XX,
    y = YY,
    instruments = Zhat,
    Zhat = Zhat,
    effective_instruments = Zhat,
    rank = qr(XX)$rank,
    df.residual = n - qr(XX)$rank
  )
  obj$Z = Z
  obj$Mz = Mz
  Hess = crossprod(XX, Mz %*% XX)/(n * (n - 1))
  HP = center_columns(Mz %*% XX/(n - 1))
  Omg = crossprod(HP * c(obj$residuals))/n
  Hessinv = safe_solve(Hess, "The linear ICM Hessian")
  obj$vcovHC = crossprod(Hessinv, Omg %*% Hessinv)/n
  obj$HC_Std.Err=sqrt(diag(obj$vcovHC))
  class(obj)=c("icm_lmreg0_fit","ivreg","ICM",Kern)
  obj
}

#==========================================================================================>
#' Generic Linear Integrated Moment Regression
#'
#' User-friendly wrapper around [icm_lmreg0.fit()] that accepts a formula and
#' data frame. This \code{0} variant mean-centres the outcome and covariates
#' before estimation and does not report an intercept estimate.
#'
#' @param formula A two-sided regression formula.
#' @param data A data frame containing the variables in \code{formula}.
#' @param instruments Optional instrument specification. This can be \code{NULL},
#'   a one-sided formula, matrix, vector, or data frame. If omitted, the
#'   regressor matrix is used.
#' @param Kern Type of kernel. See [icm_lmreg0.fit()].
#' @param vctype Type of sandwich covariance matrix.
#' @param precomputed Logical indicating whether \code{instruments} is already
#'   an \eqn{n \times n} kernel matrix.
#'
#' @return The return value of [icm_lmreg0.fit()].
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' @examples
#' ## Synthetic example
#' set.seed(123)
#' dat <- data.frame(
#'   z = rnorm(20)
#' )
#' dat$x <- dat$z + rnorm(20, sd = 0.2)
#' dat$y <- 1 + 1.5 * dat$x + rnorm(20, sd = 0.3)
#' icm_lmreg0(y ~ x, data = dat, instruments = ~ z)
#'
#' ## Empirical example
#' if (requireNamespace("ivreg", quietly = TRUE)) {
#'   data("CigaretteDemand", package = "ivreg")
#'
#'   m_iv <- ivreg::ivreg(
#'     log(packs) ~ log(rprice) + log(rincome) |
#'       salestax + log(rincome),
#'     data = CigaretteDemand,
#'     x = TRUE,
#'     y = TRUE
#'   )
#'
#'   m_icm <- icm_lmreg0(
#'     log(packs) ~ log(rprice) + log(rincome),
#'     data = CigaretteDemand,
#'     instruments = ~ salestax + log(rincome)
#'   )
#'
#'   coef(m_iv)
#'   coef(m_icm)
#' }
#'
#' @export
icm_lmreg0 = function(formula, data, instruments = NULL, Kern = "Euclid",
                     vctype = "HC3", precomputed = FALSE) {
  parsed <- parse_regression_formula(formula, data)
  Z <- if (precomputed) {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), name = "instruments")
  } else {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), default = parsed$X, name = "instruments")
  }

  obj <- icm_lmreg0.fit(
    Y = parsed$y,
    X = parsed$X,
    Z = Z,
    Kern = Kern,
    vctype = vctype,
    precomputed = precomputed
  )
  coef_names <- colnames(parsed$X)
  obj <- apply_coef_names(obj, coef_names)
  obj$call <- match.call()
  obj$formula <- formula
  obj$model <- parsed$model_frame
  obj$coef_names <- coef_names
  class(obj) <- c("icm_lmreg0", class(obj))
  obj
}
#==========================================================================================>


#==========================================================================================>
#' ICM-IV Regression
#'
#' \code{icm_lmreg1.fit} runs a generic linear integrated moment regression allowing for different
#' kernels. This \code{1} variant augments \code{X} with a constant and
#' estimates the corresponding intercept term. It also uses centred
#' instruments in the meat of the sandwich matrix.
#'
#' @param Y outcome variable
#' @param X matrix of covariates.
#' @param Z matrix of instruments
#' @param weights a vector of length \eqn{n} of weights for observations
#' @param Kern type of kernel. See Details for available kernels
#' @param vctype type of sandwich covariance matrix (see \link[sandwich]{vcovHC})
#' @param precomputed Logical indicating whether \code{Z} is already an
#'   \eqn{n \times n} kernel matrix.
#' @param cluster vector of length \eqn{n} with cluster assignments of observations.
#' @param clus.est.type options are "A" and "B". "A" sets \eqn{K(Z_i,Z_j)=0} for \eqn{i,j} in the
#' same cluster while option "B" only does so for \eqn{i=j}.
#'
#' @details The \eqn{(i,j)}'th elements of available kernel methods are
#' \describe{
#' \item{"Euclid"}{Euclidean distance between two vectors: ||Z_i-Z_j||}
#' \item{"Gauss.W"}{The weighted Gaussian kernel:
#'   \eqn{\exp[-0.5 (Z_i - Z_j)' V^{-1} (Z_i - Z_j)]} where \eqn{V} is the variance matrix of \eqn{Z}.}
#' \item{"Gauss"}{The unweighted Gaussian kernel: exp(-||Z_i-Z_j||^2)}
#' \item{"DL"}{The kernel of Dominguez & Lobato 2004: \eqn{1/n\sum{l=1}^n I(Z_i\le Z_l)I(Z_j\le Z_l)}}
#' \item{"Esc6"}{The projected version of the DL in Escanciano 2006.}
#' \item{"WMD"}{The kernel used in Antoine & Lavergne 2014. See page 60 of paper.}
#' \item{"WMDF"}{The Fuller (1977)-like modification of the kernel in Antoine & Lavergne 2014. See page 64 of paper.}
#' }
#'
#' @return A list with components including:
#'   \describe{
#'     \item{\code{coefficients}}{Estimated parameter vector.}
#'     \item{\code{vcovHC}}{Estimated covariance matrix.}
#'     \item{\code{HC_Std.Err}}{Standard errors derived from \code{vcovHC}.}
#'   }
#'   The returned object has additional classes \code{"ICM"} and the selected
#'   kernel name.
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' @importFrom stats dist
#' @importFrom sandwich vcovHC vcovCL
#' @importFrom ivreg ivreg
#'
#' @examples
#' ## Generate data and run MMD regression
#' n=200; set.seed(12); X = rnorm(n); er = (rchisq(n,df=1)-1)/sqrt(2); Z=X
#' X=scale(abs(X))+er/sqrt(2); Y=X+er
#' summary(icm_lmreg1.fit(Y=Y,X=X,Z=Z))
#' summary(ivreg::ivreg(formula = Y ~ X | Z)) #compare to conventional IV regression
#' @export

icm_lmreg1.fit = function(Y,X,Z,weights=NULL,Kern="Euclid",vctype="HC0",precomputed=FALSE,
                        cluster=NULL,clus.est.type="A"){
  X=as.matrix(cbind(1,X))
  n = length(Y)
  Z = as.matrix(Z)
  if (!is.null(cluster) && length(cluster) != n) {
    stop("'cluster' must have length equal to the number of observations.")
  }

  if (precomputed) {
    if (!all(dim(Z) == c(n, n))) {
      stop("When 'precomputed = TRUE', 'Z' must be an n x n kernel matrix.")
    }
    if (!isSymmetric(Z)) {
      stop("When 'precomputed = TRUE', 'Z' must be symmetric.")
    }
    Mz = Z
  } else {
    if (nrow(Z) != n) {
      stop("When 'precomputed = FALSE', 'Z' must have one row per observation.")
    }
    Mz = Kern.fun.0(Z, Kern = Kern, X = X[, -1, drop = FALSE], Y = Y)
  }
  if(!is.null(cluster)){
    uclus<- unique(cluster); G<- length(uclus)
    ## tailor the Kernel matrix for cluster jackknifing ...
    if(clus.est.type=="A"){
      for(g in 1:G){
        idclus.g<- which(cluster==uclus[g])
        Mz[idclus.g,idclus.g]<- 0
      }
    }else if(clus.est.type=="B"){
      diag(Mz)<- 0.0
    }else{
      stop("Estimator type under clustered data not recognised.")
    }

  }#end if(!is.null(cluster))
  Zhat = Mz%*%X/(n-1)
  obj=ivreg::ivreg(Y~as.matrix(X[,-1])|as.matrix(Zhat[,-1]),x=TRUE,weights = weights)
  obj$Z=Z; obj$Mz = Mz
  obj$Zhat = Zhat
  obj$effective_instruments = Zhat
  obj$icm_regressors = X
  obj$estimator_weights = weights
  obj$y = Y
  if(is.null(cluster)){
    obj$vcovHC=sandwich::vcovHC(obj,type=vctype)
  }else{
    obj$vcovHC=sandwich::vcovCL(obj,cluster = cluster)
  }

  obj$HC_Std.Err=sqrt(diag(obj$vcovHC))
  class(obj)=c("icm_lmreg1_fit",class(obj),"ICM",Kern)
  obj
}
#==========================================================================================>

#==========================================================================================>
#' ICM-IV Regression
#'
#' User-friendly wrapper around [icm_lmreg1.fit()] that accepts a formula and
#' data frame. This \code{1} variant includes a constant term in the regressor
#' matrix and reports an intercept estimate.
#'
#' @param formula A two-sided regression formula.
#' @param data A data frame containing the variables in \code{formula}.
#' @param instruments Optional instrument specification. This can be \code{NULL},
#'   a one-sided formula, matrix, vector, or data frame. If omitted, the
#'   regressor matrix is used.
#' @param weights Optional weights vector or a column name in \code{data}.
#' @param Kern Type of kernel. See [icm_lmreg1.fit()].
#' @param vctype Type of sandwich covariance matrix.
#' @param precomputed Logical indicating whether \code{instruments} is already
#'   an \eqn{n \times n} kernel matrix.
#' @param cluster Optional clustering vector or a column name in \code{data}.
#' @param clus.est.type Cluster handling type.
#'
#' @return The return value of [icm_lmreg1.fit()].
#'
#' @references
#' \insertRef{tsyawo-2023-feasible}{icmkit}
#'
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' @examples
#' ## Synthetic example
#' set.seed(123)
#' dat <- data.frame(
#'   z = rnorm(20),
#'   w = runif(20, 0.5, 1.5),
#'   g = rep(1:4, each = 5)
#' )
#' dat$x <- dat$z + rnorm(20, sd = 0.2)
#' dat$y <- 1 + 1.5 * dat$x + rnorm(20, sd = 0.3)
#' icm_lmreg1(y ~ x, data = dat, instruments = ~ z, weights = "w", cluster = "g")
#'
#' ## Empirical example
#' if (requireNamespace("ivreg", quietly = TRUE)) {
#'   data("CigaretteDemand", package = "ivreg")
#'
#'   m_iv <- ivreg::ivreg(
#'     log(packs) ~ log(rprice) + log(rincome) |
#'       salestax + log(rincome),
#'     data = CigaretteDemand,
#'     x = TRUE,
#'     y = TRUE
#'   )
#'
#'   m_mmd <- mmd_reg0(
#'     log(packs) ~ log(rprice) + log(rincome),
#'     data = CigaretteDemand,
#'     instruments = ~ salestax + log(rincome)
#'   )
#'
#'   m_icm <- icm_lmreg1(
#'     log(packs) ~ log(rprice) + log(rincome),
#'     data = CigaretteDemand,
#'     instruments = ~ salestax + log(rincome)
#'   )
#'
#'   cbind(
#'     ivreg = coef(m_iv),
#'     mmd = coef(m_mmd),
#'     icm = coef(m_icm)
#'   )
#' }
#'
#' @export
icm_lmreg1 = function(formula, data, instruments = NULL, weights = NULL,
                      Kern = "Euclid", vctype = "HC0", precomputed = FALSE,
                      cluster = NULL, clus.est.type = "A") {
  parsed <- parse_regression_formula(formula, data)
  Z <- if (precomputed) {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), name = "instruments")
  } else {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), default = parsed$X, name = "instruments")
  }

  obj <- icm_lmreg1.fit(
    Y = parsed$y,
    X = parsed$X,
    Z = Z,
    weights = resolve_vector_spec(weights, data, n = length(parsed$y), name = "weights"),
    Kern = Kern,
    vctype = vctype,
    precomputed = precomputed,
    cluster = resolve_vector_spec(cluster, data, n = length(parsed$y), name = "cluster"),
    clus.est.type = clus.est.type
  )
  coef_names <- c("(Intercept)", colnames(parsed$X))
  obj <- apply_coef_names(obj, coef_names)
  obj$call <- match.call()
  obj$formula <- formula
  obj$model <- parsed$model_frame
  obj$coef_names <- coef_names
  class(obj) <- c("icm_lmreg1", class(obj))
  obj
}
#==========================================================================================>


#==========================================================================================>
#' Nonlinear ICM-IV Regression
#'
#' \code{icm_nlmreg.fit} runs a generic possibly non-linear integrated moment regression allowing
#' for different kernels. This variant uses centred instruments in the meat of the sandwich matrix
#'
#' @param strtpar vector of starting values; use list() to specify lower and upper bounds for line search
#' if the parameter is a scalar
#' @param u.fun function generating the parameterised error
#' @param Xg.fun function generating the derivative of u.fun()
#' @param Y outcome variable
#' @param X matrix of covariates.
#' @param Z matrix of instruments
#' @param Intercept logical for include intercept u.fun() is non-linear in the intercept
#' @param weights a vector of length \eqn{n} of weights for observations
#' @param Kern type of kernel. See Details for available kernels
#' @param precomputed Logical indicating whether \code{Z} is already an
#'   \eqn{n \times n} kernel matrix.
#' @param cluster vector of length \eqn{n} with cluster assignments of observations.
#' @param clus.est.type options are "A" and "B". "A" sets \eqn{K(Z_i,Z_j)=0} for \eqn{i,j} in the
#' same cluster while option "B" only does so for \eqn{i=j}.
#'
#' @details The \eqn{(i,j)}'th elements of available kernel methods are
#' \describe{
#' \item{"Euclid"}{Euclidean distance between two vectors: ||Z_i-Z_j||}
#' \item{"Gauss.W"}{The weighted Gaussian kernel:
#'   \eqn{\exp[-0.5 (Z_i - Z_j)' V^{-1} (Z_i - Z_j)]} where \eqn{V} is the variance matrix of \eqn{Z}.}
#' \item{"Gauss"}{The unweighted Gaussian kernel: exp(-||Z_i-Z_j||^2)}
#' \item{"DL"}{The kernel of Dominguez & Lobato 2004: \eqn{1/n\sum{l=1}^n I(Z_i\le Z_l)I(Z_j\le Z_l)}}
#' \item{"Esc6"}{The projected version of the DL in Escanciano 2006.}
#' \item{"WMD"}{The kernel used in Antoine & Lavergne 2014. See page 60 of paper.}
#' \item{"WMDF"}{The Fuller (1977)-like modification of the kernel in Antoine & Lavergne 2014. See page 64 of paper.}
#' }
#'
#' @return A list with components including:
#'   \describe{
#'     \item{\code{coefficients}}{Estimated parameter vector.}
#'     \item{\code{vcovHC}}{Estimated covariance matrix.}
#'     \item{\code{HC_Std.Err}}{Standard errors derived from \code{vcovHC}.}
#'   }
#'   The returned object has additional classes \code{"ICM"} and the selected
#'   kernel name.
#'
#' @references
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' @importFrom stats dist optim optimise
#' @importFrom energy U_center
#'
#' @examples
#' ## Generate data and run regression
#' n=200; set.seed(12); X = rnorm(n,1,1); er = rchisq(n,df=1)/sqrt(2); Z=X
#' Y1 = X*(5/4)^2 + (5/4)*(X^2) + er
#' u.fun = function(theta,Y,X) Y - X*(theta^2) - (X^2)*theta
#' Xg.fun = function(theta,X) -2*X*theta - X^2
#' icm_nlmreg.fit(list(a=-3.0,b=3.0),u.fun,Xg.fun,Y1,X,Z)
#'
#' Y2 = exp(X*(5/4) + 1) + er
#' u.fun2<- function(par0,Y,X){Y - exp(X%*%par0)}
#' Xg.fun2<- function(par0,X){X*c(exp(X%*%par0))}
#' icm_nlmreg.fit(c(1,1),u.fun2,Xg.fun2,Y2,X,Z,Intercept=TRUE)
#' @export

icm_nlmreg.fit = function(strtpar,u.fun,Xg.fun,Y,X,Z,Intercept=F,weights=NULL,Kern="Euclid",
                        precomputed=FALSE,
                        cluster=NULL,clus.est.type="A"){
  if(Intercept){
    X=as.matrix(cbind(X,1))
  }else{X=as.matrix(X)}

  n = length(Y)
  Z = as.matrix(Z)
  if (!is.null(cluster) && length(cluster) != n) {
    stop("'cluster' must have length equal to the number of observations.")
  }
  if (!is.null(weights)) {
    if (length(weights) != n) {
      stop("'weights' must have length equal to the number of observations.")
    }
    if (any(weights < 0)) {
      stop("'weights' must be non-negative.")
    }
  }

  if (precomputed) {
    if (!all(dim(Z) == c(n, n))) {
      stop("When 'precomputed = TRUE', 'Z' must be an n x n kernel matrix.")
    }
    if (!isSymmetric(Z)) {
      stop("When 'precomputed = TRUE', 'Z' must be symmetric.")
    }
    Mz = Z
  } else if (Intercept) {
    if (nrow(Z) != n) {
      stop("When 'precomputed = FALSE', 'Z' must have one row per observation.")
    }
    Mz = Kern.fun.0(Z, Kern = Kern, X = X[, -1, drop = FALSE], Y = Y)
  } else {
    if (nrow(Z) != n) {
      stop("When 'precomputed = FALSE', 'Z' must have one row per observation.")
    }
    Mz = Kern.fun.0(Z, Kern = Kern, X = X, Y = Y)
  }

  if(!is.null(cluster)){
    uclus<- unique(cluster); G<- length(uclus)
    ## tailor the Kernel matrix for cluster jackknifing ...
    if(clus.est.type=="A"){
      for(g in 1:G){
        idclus.g<- which(cluster==uclus[g])
        Mz[idclus.g,idclus.g]<- 0
      }
    }else if(clus.est.type=="B"){
      diag(Mz)<- 0.0
    }else{
      stop("Estimator type under clustered data not recognised.")
    }

  }#end if(!is.null(cluster))
  obj=list()
  #----------- run minimisation
  # objective function
  obj_fun<- function(theta){
    U = u.fun(theta,Y,X)
    if (is.null(weights)) {
      U = U - mean(U)
    } else {
      U = weights * (U - mean(U))
    }
    c(crossprod(U,Mz%*%U))
  }

  if(length(strtpar)==1){ #univariate case
    obj$coefficients = optimise(f=obj_fun,interval=(strtpar+c(-1.5,1.5)))$minimum
    Hess = NULL
  }else if (length(strtpar)>1 & is.list(strtpar)){
    obj$coefficients = optimise(f=obj_fun,interval=c(strtpar[[1]],strtpar[[2]]))$minimum
    Hess = NULL
  }else{
    # score function
    score.fun<- function(theta){
      U = u.fun(theta,Y,X)
      Xg = Xg.fun(theta,X)
      for(j in 1:ncol(Xg)){Xg[,j] = Xg[,j] - mean(Xg[,j])}
      if (is.null(weights)) {
        U = U - mean(U)
      } else {
        U = weights * (U - mean(U))
      }
      c(2*crossprod(U,Mz%*%Xg))
    }
    ans=optim(par = strtpar, fn=obj_fun, gr=score.fun, method="BFGS", hessian=FALSE)
    obj$coefficients = ans$par
    #Hess = ans$hessian/(n*(n-1))
    Hess = NULL
  }

  Xg = center_columns(Xg.fun(obj$coefficients,X))
  Uhat = u.fun(obj$coefficients,Y,X)
  #Uhat = Uhat - mean(Uhat)

  if(is.null(Hess)){
    Hess = crossprod(Xg,Mz%*%Xg)/(n*(n-1))
  }

  HP = center_columns(Mz%*%Xg/(n-1))

  Omg = crossprod(HP*c(Uhat))/n
  Hessinv = safe_solve(Hess, "The nonlinear ICM Hessian")
  obj$vcovHC = crossprod(Hessinv,Omg%*%Hessinv)/n
  obj$HC_Std.Err=sqrt(diag(obj$vcovHC))
  obj$Y = Y
  obj$y = Y
  obj$X = X
  obj$x = X
  obj$Z = Z
  obj$Mz = Mz
  obj$residuals = c(Uhat)
  obj$fitted.values = c(Y - Uhat)
  obj$Gmat = Xg
  obj$HP = HP
  obj$Hess = Hess
  obj$Hessinv = Hessinv
  obj$Omg = Omg
  obj$IF_mat = (HP * c(Uhat)) %*% Hessinv
  obj$estimator_weights = weights
  class(obj)=c("icm_nlmreg_fit",class(obj),"ICM",Kern)
  obj
}
#==========================================================================================>


#==========================================================================================>
#' Nonlinear ICM-IV Regression
#'
#' User-friendly wrapper around [icm_nlmreg.fit()] that accepts a formula and
#' data frame.
#'
#' @param formula A two-sided regression formula.
#' @param data A data frame containing the variables in \code{formula}.
#' @param strtpar Starting values passed to [icm_nlmreg.fit()].
#' @param u.fun Function generating the parameterised error.
#' @param Xg.fun Function generating the derivative of \code{u.fun()}.
#' @param instruments Optional instrument specification. This can be \code{NULL},
#'   a one-sided formula, matrix, vector, or data frame. If omitted, the
#'   regressor matrix is used.
#' @param Intercept Logical indicating whether the nonlinear specification
#'   should include an intercept in \code{u.fun()}.
#' @param weights Optional weights vector or a column name in \code{data}.
#' @param Kern Type of kernel. See [icm_nlmreg.fit()].
#' @param precomputed Logical indicating whether \code{instruments} is already
#'   an \eqn{n \times n} kernel matrix.
#' @param cluster Optional clustering vector or a column name in \code{data}.
#' @param clus.est.type Cluster handling type.
#'
#' @return The return value of [icm_nlmreg.fit()].
#'
#' @references
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' @examples
#' dat <- data.frame(y = rexp(20), x = runif(20), z = rnorm(20))
#' u.fun <- function(theta, Y, X) Y - exp(X[, 1] * theta)
#' Xg.fun <- function(theta, X) matrix(-X[, 1] * exp(X[, 1] * theta), ncol = 1)
#' icm_nlmreg(y ~ x, data = dat, strtpar = 0.5, u.fun = u.fun,
#'            Xg.fun = Xg.fun, instruments = ~ z)
#'
#' @export
icm_nlmreg = function(formula, data, strtpar, u.fun, Xg.fun, instruments = NULL,
                      Intercept = FALSE, weights = NULL, Kern = "Euclid",
                      precomputed = FALSE, cluster = NULL, clus.est.type = "A") {
  parsed <- parse_regression_formula(formula, data)
  Z <- if (precomputed) {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), name = "instruments")
  } else {
    resolve_matrix_spec(instruments, data, n = length(parsed$y), default = parsed$X, name = "instruments")
  }

  obj <- icm_nlmreg.fit(
    strtpar = strtpar,
    u.fun = u.fun,
    Xg.fun = Xg.fun,
    Y = parsed$y,
    X = parsed$X,
    Z = Z,
    Intercept = Intercept,
    weights = resolve_vector_spec(weights, data, n = length(parsed$y), name = "weights"),
    Kern = Kern,
    precomputed = precomputed,
    cluster = resolve_vector_spec(cluster, data, n = length(parsed$y), name = "cluster"),
    clus.est.type = clus.est.type
  )
  coef_names <- names(strtpar)
  if (is.null(coef_names) || anyNA(coef_names) || any(coef_names == "")) {
    coef_names <- paste0("theta", seq_along(obj$coefficients))
  }
  obj <- apply_coef_names(obj, coef_names)
  obj$call <- match.call()
  obj$formula <- formula
  obj$model <- parsed$model_frame
  obj$coef_names <- coef_names
  class(obj) <- c("icm_nlmreg", class(obj))
  obj
}
#==========================================================================================>
