#' @export
print.icm_chi_test_result <- function(x, digits = max(3L, getOption("digits") - 2L), ...) {
  cat("\nICM chi^2 Specification Test\n")
  if (!is.null(x$kernel)) {
    cat("Kernel: ", x$kernel, "\n", sep = "")
  }
  cat("Statistic: ", formatC(x$chi2, digits = digits, format = "fg"), "\n", sep = "")
  cat("P-value: ", format.pval(x$p.value, digits = digits), "\n", sep = "")
  invisible(x)
}

#' @export
print.icm_lmb_test_result <- function(x, digits = max(3L, getOption("digits") - 2L), ...) {
  cat("\nBootstrap ICM Specification Test\n")
  if (!is.null(x$kernel)) {
    cat("Kernel: ", x$kernel, "\n", sep = "")
  }
  if (!is.null(x$B)) {
    cat("Bootstrap draws: ", x$B, "\n", sep = "")
  }
  cat("Statistic: ", formatC(x$statistic, digits = digits, format = "fg"), "\n", sep = "")
  cat("P-value: ", format.pval(x$p.value, digits = digits), "\n", sep = "")
  invisible(x)
}

#' @export
print.icm_multb_test_result <- function(x, digits = max(3L, getOption("digits") - 2L), ...) {
  cat("\nMultiplier-Bootstrap ICM Specification Test\n")
  if (!is.null(x$kernel)) {
    cat("Kernel: ", x$kernel, "\n", sep = "")
  }
  if (!is.null(x$B)) {
    cat("Bootstrap draws: ", x$B, "\n", sep = "")
  }
  cat("Statistic: ", formatC(x$statistic, digits = digits, format = "fg"), "\n", sep = "")
  cat("P-value: ", format.pval(x$p.value, digits = digits), "\n", sep = "")
  invisible(x)
}
