#===============================================================================#
#' Kernel Matrix of Escanciano (2006)
#'
#' Wrapper for a compiled C routine that computes the kernel matrix proposed in
#' Escanciano (2006, *Econometric Theory*). This kernel is a projected
#' version of the Domínguez–Lobato (2004) kernel.
#'
#' @param Z Numeric matrix of instruments of dimension \eqn{n \times p_Z}.
#'
#' @return A numeric matrix of dimension \eqn{n \times n} representing the kernel.
#'
#' @examples
#' set.seed(12)
#' Z <- cbind(rnorm(5), abs(rnorm(5)))
#' Kern.fun_Esc6(Z)
#'
#' @useDynLib icmkit, .registration = TRUE
#' @keywords internal
#' @noRd
Kern.fun_Esc6 <- function(Z) {
  Z <- as.matrix(Z)
  n <- as.integer(nrow(Z))
  p <- as.integer(ncol(Z))
  Z <- as.double(Z)
  Omg <- as.double(matrix(0.0, n, n))
  ans <- .C("Kern_Esc", Z, Omg = Omg, n, p)
  matrix(ans$Omg, n, n)
}
#===============================================================================#


#===============================================================================#
#' Kernel Matrix of Domínguez & Lobato (2004)
#'
#' Wrapper for a compiled C routine computing the integrated conditional moment
#' (ICM) kernel of Domínguez and Lobato (2004, *Econometrica*).
#'
#' @param Z Numeric matrix of instruments of dimension \eqn{n \times p_Z}.
#'
#' @return A numeric matrix of dimension \eqn{n \times n}.
#'
#' @examples
#' set.seed(12)
#' Z <- cbind(rnorm(5), abs(rnorm(5)))
#' Kern.fun_DL(Z)
#'
#' @useDynLib icmkit, .registration = TRUE
#' @keywords internal
#' @noRd
Kern.fun_DL <- function(Z) {
  Z <- as.matrix(Z)
  n <- as.integer(nrow(Z))
  p <- as.integer(ncol(Z))
  Z <- as.double(Z)
  Omg <- as.double(matrix(0.0, n, n))
  ans <- .C("Kern_DL", Z, Omg = Omg, n, p)
  matrix(ans$Omg, n, n)
}
#===============================================================================#


#===============================================================================#
#' Construction of ICM Kernel Matrices
#'
#' \code{Kern.fun.0} constructs the \eqn{n \times n} kernel matrix used in the
#' integrated conditional moment (ICM) class of estimators and specification tests.
#'
#' @param Z Numeric matrix of instruments (\eqn{n \times p_Z}).
#' @param Kern Character string specifying the kernel type.
#'   Options include:
#'   \describe{
#'     \item{"Euclid"}{Negative Euclidean distance: \eqn{-\|Z_i - Z_j\|}.}
#'     \item{"Gauss"}{Unweighted Gaussian: \eqn{\exp(-\|Z_i - Z_j\|^2)}.}
#'     \item{"Gauss.W"}{Weighted Gaussian:
#'       \eqn{\exp[-\tfrac{1}{2}(Z_i - Z_j)'V^{-1}(Z_i - Z_j)]}, where \eqn{V = \mathrm{Var}(Z)}.}
#'     \item{"DL"}{Domínguez–Lobato (2004): \eqn{\tfrac{1}{n}\sum_{l=1}^n \mathbf{1}\{Z_i \le Z_l\}\mathbf{1}\{Z_j \le Z_l\}}.}
#'     \item{"Esc6"}{Escanciano (2006) projection of DL.}
#'     \item{"WMD"}{Antoine–Lavergne (2014) kernel, p. 60.}
#'     \item{"WMDF"}{Fuller-type WMD kernel (Antoine–Lavergne 2014, p. 64).}
#'     \item{"Laplace"}{Laplace kernel: \eqn{\exp(-\|Z_i - Z_j\|)}.}
#'   }
#' @param X Optional matrix of endogenous covariates (demeaned).
#' @param Y Optional vector of outcomes (demeaned).
#'
#' @details The function delegates to \code{Kern.fun_DL()} and
#' \code{Kern.fun_Esc6()} for the DL and Esc6 kernels, respectively.
#'
#' @return A symmetric numeric matrix of dimension \eqn{n \times n}.
#'
#' @importFrom stats dist cov
#' @examples
#' set.seed(12)
#' X <- rnorm(5)
#' Z <- cbind(X, abs(X))
#' Kern.fun.0(Z, "DL")
#' @keywords internal
#' @noRd
Kern.fun.0 <- function(Z, Kern = "Euclid", X = NULL, Y = NULL) {
  Z <- as.matrix(Z)
  n <- nrow(Z)
  distZ <- function(mat) as.matrix(dist(mat))
  if (Kern == "Euclid") {
    Omg <- -distZ(Z)
  } else if (Kern == "Gauss.W") {
    cov_inv <- safe_solve(stats::cov(Z), "The weighted Gaussian kernel covariance matrix")
    Omg <- exp(-0.5 * distZ(Z %*% expm::sqrtm(cov_inv))^2)
  } else if (Kern == "Gauss") {
    Omg <- exp(-0.5 * distZ(Z)^2)
    diag(Omg) <- 0.0
  } else if (Kern == "DL") {
    Omg <- Kern.fun_DL(Z)
  } else if (Kern == "Esc6") {
    Omg <- Kern.fun_Esc6(Z)
  } else if (Kern == "WMD") {
    if (is.null(X) || is.null(Y))
      stop("WMD kernel requires both X and Y.")
    Z_scaled <- scale(Z)
    Omg <- (1 / sqrt(2 * pi))^ncol(Z) * exp(-0.5 * distZ(Z_scaled)^2)
    diag(Omg) <- 0
    YX <- as.matrix(cbind(Y, 1, X))
    yx_inv <- safe_solve(crossprod(YX), "The WMD kernel augmented regressor cross-product matrix")
    diag(Omg) <- -min(Re(eigen(yx_inv %*% (crossprod(YX, Omg) %*% YX), only.values = TRUE)$values))
  } else if (Kern == "WMDF") {
    if (is.null(X) || is.null(Y))
      stop("WMDF kernel requires both X and Y.")
    Z_scaled <- scale(Z)
    Omg <- (1 / sqrt(2 * pi))^ncol(Z) * exp(-0.5 * distZ(Z_scaled)^2)
    diag(Omg) <- 0
    YX <- as.matrix(cbind(Y, 1, X))
    yx_inv <- safe_solve(crossprod(YX), "The WMDF kernel augmented regressor cross-product matrix")
    lam <- min(Re(eigen(yx_inv %*% (crossprod(YX, Omg) %*% YX), only.values = TRUE)$values))
    diag(Omg) <- -(lam - (1 - lam) / n) / (1 - (1 - lam) / n)
  } else if (Kern == "Laplace") {
    Omg <- exp(-distZ(Z))
  } else {
    stop("The kernel method '", Kern, "' is not available.")
  }
  Omg
}
#===============================================================================#


#===============================================================================#
#' Product Sinc Kernel (Uniform)
#'
#' Computes a product kernel based on the uniform spectral density,
#' using \eqn{\sin(x)/x} factors across instrument dimensions.
#'
#' @param Z Numeric matrix (\eqn{n \times p_Z}).
#'
#' @return A symmetric numeric matrix (\eqn{n \times n}).
#' @keywords internal
#' @noRd
Kern.fun_muUnif <- function(Z) {
  Zdiff.ARRAY <- diffZ(as.matrix(Z))
  n <- dim(Zdiff.ARRAY)[1]
  Omg <- matrix(0, n, n)
  Omg <- sin(Zdiff.ARRAY[,,1]) / Zdiff.ARRAY[,,1]
  ID <- Zdiff.ARRAY[,,1] == 0
  Omg[ID] <- 1
  for (k in 2:dim(Zdiff.ARRAY)[3]) {
    Om <- sin(Zdiff.ARRAY[,,k]) / Zdiff.ARRAY[,,k]
    Om[Zdiff.ARRAY[,,k] == 0] <- 1
    Omg <- Omg * Om
  }
  Omg
}
#===============================================================================#


#===============================================================================#
#' Product Triangular Kernel
#'
#' Computes a product kernel based on the triangular spectral density:
#' \eqn{-2[\cos(x) - 1]/x^2}.
#'
#' @param Z Numeric matrix (\eqn{n \times p_Z}).
#'
#' @return A symmetric numeric matrix (\eqn{n \times n}).
#' @keywords internal
#' @noRd
Kern.fun_muTri <- function(Z) {
  Zdiff.ARRAY <- diffZ(as.matrix(Z))
  n <- dim(Zdiff.ARRAY)[1]
  Omg <- matrix(0, n, n)
  Omg <- -2 * (cos(Zdiff.ARRAY[,,1]) - 1) / (Zdiff.ARRAY[,,1]^2)
  Omg[Zdiff.ARRAY[,,1] == 0] <- 1
  for (k in 2:dim(Zdiff.ARRAY)[3]) {
    Om <- -2 * (cos(Zdiff.ARRAY[,,k]) - 1) / (Zdiff.ARRAY[,,k]^2)
    Om[Zdiff.ARRAY[,,k] == 0] <- 1
    Omg <- Omg * Om
  }
  Omg
}
#===============================================================================#


#===============================================================================#
#' Power Euclidean Kernel
#'
#' Computes the powered Euclidean distance kernel: \eqn{-\|Z_i - Z_j\|^{\alpha}}.
#'
#' @param Z Numeric matrix (\eqn{n \times p_Z}).
#' @param alpha Power parameter \eqn{\alpha > 0}.
#'
#' @return Numeric matrix (\eqn{n \times n}).
#' @keywords internal
#' @noRd
Kern.fun_Euclid.a <- function(Z, alpha = 1.0) {
  -as.matrix(dist(Z))^alpha
}
#===============================================================================#


#===============================================================================#
#' Product CDF Kernel
#'
#' Computes the product of componentwise probability densities of
#' the differences \eqn{Z_i - Z_j} under a chosen distribution.
#'
#' @param Z Numeric matrix (\eqn{n \times p_Z}).
#' @param CDF Character string, one of `"Logistic"` or `"Cauchy"`.
#'
#' @return Numeric matrix (\eqn{n \times n}).
#' @keywords internal
#' @noRd
Kern.fun_ProdCDF <- function(Z, CDF = "Logistic") {
  CDFun <- switch(CDF,
                  "Logistic" = dlogis,
                  "Cauchy"   = dcauchy,
                  stop("CDF must be 'Logistic' or 'Cauchy'."))
  Zdiff.ARRAY <- diffZ(as.matrix(Z))
  Omg <- CDFun(Zdiff.ARRAY[,,1])
  for (k in 2:dim(Zdiff.ARRAY)[3]) {
    Omg <- Omg * CDFun(Zdiff.ARRAY[,,k])
  }
  Omg
}
#===============================================================================#


#===============================================================================#
#' Pairwise Column-Wise Differences
#'
#' Computes all pairwise differences \eqn{Z_i - Z_j} and stores them in a
#' three-dimensional array of dimension \eqn{n \times n \times p_Z}.
#'
#' @param Z Numeric matrix (\eqn{n \times p_Z}).
#'
#' @return Numeric array \eqn{(n, n, p_Z)} with
#' entries \eqn{Z[i,] - Z[j,]}.
#'
#' @examples
#' set.seed(1)
#' Z <- matrix(rnorm(12), 4, 3)
#' A <- diffZ(Z)
#' all.equal(A[2,1,], Z[2,] - Z[1,])
#' all.equal(A[1,2,], -(Z[2,] - Z[1,]))
#'
#' @useDynLib icmkit, .registration = TRUE
#' @keywords internal
#' @noRd
diffZ <- function(Z) {
  Z <- as.matrix(Z)
  .Call("C_diffZ", Z)
}
#===============================================================================#


#===============================================================================#
#' Unified Kernel Constructor
#'
#' High-level dispatcher for various integrated conditional moment (ICM)
#' kernel constructions defined in this package.
#'
#' @param Z Numeric matrix (\eqn{n \times p_Z}).
#' @param Kern Character string specifying the ICM kernel type.
#'   Supported: `"Unif"`, `"muTri"`, `"Euclid.alpha"`, `"Logistic"`,
#'   `"Cauchy"`, or any option accepted by \code{Kern.fun.0}.
#' @param alf Numeric scalar used when \code{Kern == "Euclid.alpha"}.
#'
#' @details
#' The integrated conditional moment kernels implemented by \code{Kern.fun()}
#' include:
#' \itemize{
#'   \item the Domínguez–Lobato kernel \insertRef{dominguez2004consistent}{icmkit},
#'   \item the projected kernel of Escanciano \insertRef{escanciano2006consistent}{icmkit},
#'   \item and kernels used in Antoine and Lavergne \insertRef{antoine2014conditional}{icmkit}.
#' }
#'
#' @return Numeric matrix (\eqn{n \times n}) corresponding to the chosen kernel.
#'
#' @references
#' \insertRef{dominguez2004consistent}{icmkit}
#'
#' \insertRef{escanciano2006consistent}{icmkit}
#'
#' \insertRef{antoine2014conditional}{icmkit}
#'
#' @export
Kern.fun <- function(Z, Kern = "Gauss", alf = 1.0) {
  if (Kern == "Unif") {
    Ker <- Kern.fun_muUnif(Z)
  } else if (Kern == "muTri") {
    Ker <- Kern.fun_muTri(Z)
  } else if (Kern == "Euclid.alpha") {
    Ker <- Kern.fun_Euclid.a(Z, alpha = alf)
  } else if (Kern == "Logistic") {
    Ker <- Kern.fun_ProdCDF(Z, CDF = "Logistic")
  } else if (Kern == "Cauchy") {
    Ker <- Kern.fun_ProdCDF(Z, CDF = "Cauchy")
  } else {
    Ker <- Kern.fun.0(Z, Kern = Kern)
  }
  Ker
}
#===============================================================================#
