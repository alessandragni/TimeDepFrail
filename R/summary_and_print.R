#' @title Summary Method for AdPaik Objects
#'
#' @description
#' `summary` method for objects of class `"AdPaik"`. It collects the main fit
#' information: log-likelihood and AIC, the stopping status of the algorithm,
#' the agreement among multiple starts, the first-order optimality check
#' (projected gradient, parameters at a bound and relative distance to the
#' optimum), and the regression coefficients with their standard errors.
#'
#' @param object An object of class `"AdPaik"`, returned by [AdPaikModel()].
#' @param ... Additional arguments (currently unused).
#'
#' @return
#' An object of class `"summary.AdPaik"`, a list with the elements printed by
#' [print.summary.AdPaik()]: `call`, `cluster`, `logLik`, `AIC`, `convergence`,
#' `starts` (`NULL` for a single start), `gradient_check`, `parameters_info`,
#' `n_intervals`, `n_regressors`, `regressors` (estimates with standard errors in
#' parentheses) and `se_note` (a note when standard errors are conditional on
#' parameters at a bound or unavailable, otherwise `NULL`).
#'
#' @seealso [AdPaikModel()], [print.AdPaik()], [coef.AdPaik()], [confint.AdPaik()]
#'
#' @export
#' @method summary AdPaik
summary.AdPaik <- function(object, ...) {
  check.result(object)
  
  params_categories <- object$ParametersCategories
  n_categories <- length(params_categories)
  L <- n_intervals <- params_categories[1]
  R <- n_regressors <- params_categories[2]
  
  n_params <- object$NParameters
  optimal_parameters <- rep(0, n_params)
  for (p in 1:n_params) {
    optimal_parameters[p] <- paste0(round(object$OptimalParameters[p], 4), " (", round(object$StandardErrorParameters[p], 4), ")")
  }
  
  betar <- optimal_parameters[(L + 1):(L + R)]
  
  convergence <- if (object$Status) {
    paste("TRUE (Log-likelihood tolerance reached in", object$NRun, "runs).")
  } else {
    "FALSE (Log-likelihood tolerance not reached)"
  }
  
  # Explain standard errors that are conditional on boundary parameters or unavailable
  inference <- object$ParameterInference
  se_note <- NULL
  if (!is.null(inference) && inference$status != "ok") {
    se_note <- if (startsWith(inference$status, "conditional on") && length(inference$fixed)) {
      labels <- params_labels(L, object$Regressors)
      paste0("Standard errors are conditional on parameters fixed at their bounds: ",
             paste(labels[inference$fixed], collapse = ", "), ".")
    } else paste0("Standard errors unavailable: ", inference$status, ".")
  }

  # Multi-start: how many starts reached the best log-likelihood
  starts <- object$Starts
  starts_note <- NULL
  if (!is.null(starts) && nrow(starts) > 1) {
    best <- max(starts$Loglikelihood)
    n_best <- sum(best - starts$Loglikelihood < 1e-3)
    n_optima <- length(unique(round(starts$Loglikelihood, 3)))
    starts_note <- paste0(nrow(starts), " starts: ", n_best, " reached the best log-likelihood (within 1e-3); ",
                          n_optima, " distinct log-likelihood values.")
  }

  summary_list <- list(
    call = paste(object$formula[2], object$formula[1], object$formula[3]),
    cluster = paste0("Cluster variable '", object$ClusterVariable, "' (", object$NClusters, " clusters)."),
    logLik = round(object$Loglikelihood, 4),
    AIC = round(object$AIC, 4),
    convergence = convergence,
    starts = starts_note,
    gradient_check = format_gradient_check(object$GradientCheck),
    parameters_info = paste0(
      "Overall number of estimated parameters ", object$NParameters,
      " divided as (phi, beta, mu1, nu, gammak) = (", paste(params_categories, collapse = ","), ")"
    ),
    n_intervals = n_intervals,
    n_regressors = n_regressors,
    regressors = stats::setNames(betar, object$Regressors),
    se_note = se_note
  )
  
  class(summary_list) <- "summary.AdPaik"
  return(summary_list)
}

#-------------------------------------------------------------------------------

#' @title Print Method for summary.AdPaik Objects
#'
#' @description
#' `print` method for objects of class `"summary.AdPaik"`. Formats and prints the model summary.
#'
#' @param x An object of class `"summary.AdPaik"`.
#' @param ... Additional arguments (currently unused).
#'
#' @return
#' Prints the summary and returns `x` invisibly.
#'
#' @export
#' @method print summary.AdPaik
print.summary.AdPaik <- function(x, ...) {
  sep_line <- "-------------------------------------------------------------------------------"
  
  output <- c(
    "Output of the 'Adapted Paik et al.'s Model'",
    sep_line,
    paste("Call:", x$call),
    x$cluster,
    sep_line,
    paste("Log-likelihood:", x$logLik),
    paste("AIC:", x$AIC),
    paste("Status of the algorithm:", x$convergence),
    if (!is.null(x$starts)) paste("Multi-start:", x$starts),
    x$gradient_check,
    sep_line,
    x$parameters_info,
    paste("with: number of intervals =", x$n_intervals, ", number of regressors =", x$n_regressors, "."),
    sep_line,
    "Estimated regressors (standard error):"
  )
  
  for (r in names(x$regressors)) {
    output <- c(output, paste(r, ":", x$regressors[r]))
  }
  if (!is.null(x$se_note)) output <- c(output, x$se_note)
  
  output <- c(output, sep_line)
  cat(paste(output, collapse = "\n"), "\n")
  invisible(x)
}




#-------------------------------------------------------------------------------
#' Print method for AdPaik objects
#'
#' Prints the model structure and a table with all estimated parameters, their
#' standard errors and 95% confidence limits, followed by the first-order
#' optimality check. Parameters are labelled `phi_k`, the regressor names, `mu1`,
#' `nu` and `gamma_k`. Use [summary.AdPaik()] for a compact overview.
#'
#' @param x An object of class `AdPaik`, returned by [AdPaikModel()].
#' @param ... Additional arguments (not used).
#'
#' @return Prints the fitted model and returns `x` invisibly.
#' @export
print.AdPaik <- function(x, ...) {
  # Check if x is an AdPaik object
  if (!inherits(x, "AdPaik")) {
    stop("The input object is not of class 'AdPaik'.")
  }

  cat("\n'Adapted Paik et al.' Model\n")
  cat(rep("-", 30), "\n", sep = "")

  if (!is.null(x$formula)) {
    cat("Formula: ", paste(deparse(x$formula), collapse = " "), "\n")
  }
  cat("Number of intervals:", x$NIntervals, "- number of regressors:", x$NRegressors, "\n")
  cat("Log-likelihood:", round(x$Loglikelihood, 4), "- AIC:", round(x$AIC, 4), "\n")
  cat(sprintf("Overall number of parameters: %d, divided as (phi, beta, mu1, nu, gammak) = (%s)\n",
              x$NParameters, paste(x$ParametersCategories, collapse = ",")))

  # One table with estimates, standard errors and confidence limits
  table <- cbind(Estimate = x$OptimalParameters)
  if (!is.null(x$StandardErrorParameters))
    table <- cbind(table, "Std. Error" = x$StandardErrorParameters)
  if (!is.null(x$ParametersCI$ParamsCI_left)) {
    ci <- cbind(x$ParametersCI$ParamsCI_left, x$ParametersCI$ParamsCI_right)
    colnames(ci) <- format_perc(c(0.025, 0.975), 3)
    table <- cbind(table, ci)
  }
  regressors <- if (length(x$Regressors) == x$NRegressors) x$Regressors
                else paste0("beta_", seq_len(x$NRegressors))
  rownames(table) <- params_labels(x$NIntervals, regressors)
  cat("\nEstimated parameters:\n")
  print(signif(table, 4))
  if (!is.null(x$StandardErrorParameters) && anyNA(x$StandardErrorParameters))
    cat("NA standard errors: parameters at a bound, or unavailable information (see summary()).\n")

  cat("\n")
  cat(format_gradient_check(x$GradientCheck), sep = "\n")

  # Return object invisibly
  invisible(x)
}
