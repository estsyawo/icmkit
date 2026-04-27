build_summary_icm_reg <- function(object, method, stat_label = "t value",
                                  p_label = "Pr(>|t|)") {
  estimates <- object$coefficients
  vc <- object$vcovHC %||% object$MMD_VC
  se <- sqrt(diag(vc))
  stat <- estimates / se

  df_res <- if (inherits(object, "ivreg")) stats::df.residual(object) else NA_real_
  pval <- if (is.finite(df_res)) {
    2 * stats::pt(abs(stat), df = df_res, lower.tail = FALSE)
  } else {
    2 * stats::pnorm(abs(stat), lower.tail = FALSE)
  }

  coef_table <- cbind(
    Estimate = estimates,
    `Std. Error` = se,
    stat,
    pval
  )
  colnames(coef_table)[3] <- stat_label
  colnames(coef_table)[4] <- p_label

  out <- list(
    call = object$call,
    formula = object$formula,
    method = method,
    kernel = object$kernel %||% if ("ICM" %in% class(object)) class(object)[which(class(object) == "ICM") + 1L] else NULL,
    nobs = if (!is.null(object$model)) nrow(object$model) else length(stats::residuals(object)),
    coefficients = coef_table
  )
  class(out) <- "summary_icm_reg"
  out
}

`%||%` <- function(x, y) if (is.null(x)) y else x

#' @export
summary.mmd_reg0_fit <- function(object, ...) {
  build_summary_icm_reg(object, method = "MMD Regression")
}

#' @export
summary.mmd_reg1_fit <- function(object, ...) {
  build_summary_icm_reg(object, method = "MMD Regression with Intercept")
}

#' @export
summary.mmd_reg0 <- function(object, ...) {
  build_summary_icm_reg(object, method = "MMD Regression")
}

#' @export
summary.icm_lmreg0_fit <- function(object, ...) {
  build_summary_icm_reg(object, method = "Linear ICM Regression")
}

#' @export
summary.icm_lmreg1_fit <- function(object, ...) {
  build_summary_icm_reg(object, method = "Linear ICM-IV Regression")
}

#' @export
summary.mmd_reg1 <- function(object, ...) {
  build_summary_icm_reg(object, method = "MMD Regression with Intercept")
}

#' @export
summary.icm_lmreg0 <- function(object, ...) {
  build_summary_icm_reg(object, method = "Linear ICM Regression")
}

#' @export
summary.icm_lmreg1 <- function(object, ...) {
  build_summary_icm_reg(object, method = "Linear ICM-IV Regression")
}

#' @export
summary.icm_nlmreg <- function(object, ...) {
  build_summary_icm_reg(
    object,
    method = "Nonlinear ICM Regression",
    stat_label = "z value",
    p_label = "Pr(>|z|)"
  )
}

#' @export
print.summary_icm_reg <- function(x, digits = max(3L, getOption("digits") - 2L), ...) {
  cat("\n", x$method, "\n", sep = "")
  if (!is.null(x$formula)) {
    cat("Formula: ", paste(deparse(x$formula), collapse = " "), "\n", sep = "")
  }
  if (!is.null(x$kernel)) {
    cat("Kernel: ", x$kernel, "\n", sep = "")
  }
  cat("Observations: ", x$nobs, "\n\n", sep = "")
  cat("Coefficients:\n")
  stats::printCoefmat(x$coefficients, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  invisible(x)
}
