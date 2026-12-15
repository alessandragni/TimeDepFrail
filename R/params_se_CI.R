#' @title
#' Standard Error of the Parameters
#'
#' @description
#' Function for computing the standard error of each optimal parameter, estimated through the
#' constraint multi-dimensional optimization.
#' The procedure for the computation is based on the numerical approximation of the second derivative
#' of the log-likelihood function, by the 'centered finite difference scheme' with an accuracy of the second order.
#'
#' @details
#' Invert the full observed information on logit(mu1), log(nu), log(gamma)
#' scales, then apply the delta method. Mixed derivatives are included.
#' Parameters at an optimization boundary (within 1e-5 * max(1, abs(parameter))) are
#' held fixed at their bound values: the information of the remaining parameters is
#' inverted, giving standard errors conditional on the boundary values, and the boundary
#' parameters get NA with a diagnostic warning. If that information is
#' non-positive-definite or numerically singular, all standard errors are NA.
#'
#' The function requires the optimal parameter vector and other parameters-related variables, to check:
#' - the right numerosity of the parameter vector
#' - the correct range existence of each parameter (i.e. each parameter lies in its range).
#'
#' @param optimal_params Numerical vector of optimal parameters. Its length (i.e. number of parameters) is equal to \eqn{n_p}.
#' @param params_range_min Numerical vector of length equal to \eqn{n_p}, containing the minimum range of each parameter.
#' @param params_range_max Numerical vector of length equal to \eqn{n_p}, containing the maximum range of each parameter.
#' @param dataset Dataset containing the value of the regressors for all individuals in the study.
#' @param centre vector containing the group membership of each individual and that induces the clustering subdivision.
#' @param time_axis Temporal domain.
#' Its number of intervals corresponds to the length of the time-domain minus 1
#' @param dropout_matrix Binary matrix of dimension (n_individuals, n_intervals).
#' The sum of the elements of each row must be (1), if the associated individual failed in a precise interval, and (0) if the individual
#' did not fail in the @time-axis.
#' Therefore, if an individual failed in the time-domain, the interval in which he failed will have value (1) and the others (0).
#' @param e_matrix Matrix of dimension (n_individuals, n_intervals) where each element contains the resolution of the temporal
#' integral for that individual in that interval, thorugh the 'e_time_fun' function.
#' @param h_dd Relative finite-difference step on the transformed scale; each step is
#' h_dd * max(1, abs(transformed parameter)).
#'
#' @return Numeric standard-error vector with an 'inference' attribute containing
#' covariance matrices, transformed parameters, transformation indices, diagnostic status
#' and the indices of the parameters held fixed at a bound.
#' 
#' @keywords internal

params_se <- function(optimal_params, params_range_min, params_range_max,
                      dataset, centre, time_axis, dropout_matrix, e_matrix, h_dd){

  n <- length(optimal_params)
  mu_index <- length(time_axis) - 1L + ncol(dataset) + 1L
  positive <- seq.int(mu_index + 1L, n)
  if (length(h_dd) != 1L || !is.finite(h_dd) || h_dd <= 0)
    stop("'h_dd' must be a finite positive number.")
  if (any(!is.finite(optimal_params)) || optimal_params[mu_index] <= 0 ||
      optimal_params[mu_index] >= 1 || any(optimal_params[positive] <= 0))
    stop("Parameter inference requires 0 < mu1 < 1 and positive nu and gamma.")

  q <- optimal_params
  q[mu_index] <- stats::qlogis(q[mu_index])
  q[positive] <- log(q[positive])
  loglik_q <- function(q) {
    p <- q
    p[mu_index] <- stats::plogis(q[mu_index])
    p[positive] <- exp(q[positive])
    ll_AdPaik_eval(p, dataset, centre, time_axis, dropout_matrix, e_matrix)
  }
  # Parameters at an optimization bound are held fixed: the observed information
  # of the remaining parameters gives their covariance conditional on the bound values.
  bounds <- near_bounds(optimal_params, params_range_min, params_range_max)
  fixed <- sort(c(bounds$lower, bounds$upper))
  free <- setdiff(seq_len(n), fixed)
  covariance_q <- matrix(NA_real_, n, n)
  if (length(free)) {
    loglik_free <- function(q_free) {
      q_full <- q
      q_full[free] <- q_free
      loglik_q(q_full)
    }
    info <- frailty_information(loglik_free, q[free], h_dd * pmax(1, abs(q[free])))
    covariance_q[free, free] <- info$covariance
    status <- info$status
  } else {
    status <- "all estimates at or near an optimization boundary"
  }
  if (length(fixed)) {
    fixed_note <- paste0("parameters at or near an optimization boundary (parameter indices: ",
                         paste(fixed, collapse = ", "), ")")
    status <- if (status == "ok") paste("conditional on", fixed_note)
              else paste0(status, ", after fixing ", fixed_note)
  }
  info <- list(covariance = covariance_q, status = status)
  jacobian <- rep(1, n)
  jacobian[mu_index] <- optimal_params[mu_index] * (1 - optimal_params[mu_index])
  jacobian[positive] <- optimal_params[positive]
  covariance <- info$covariance * outer(jacobian, jacobian)
  se <- sqrt(diag(covariance))
  attr(se, "inference") <- list(covariance = covariance,
    covariance_q = info$covariance, q = q, mu_index = mu_index,
    positive = positive, status = info$status, fixed = fixed)
  if (startsWith(info$status, "conditional on"))
    warning(paste0("Parameter standard errors and Wald intervals are ", info$status,
                   ". These parameters are treated as known and have NA standard errors; ",
                   "the reported uncertainty ignores their estimation."),
            call. = FALSE)
  else if (info$status != "ok")
    warning(paste0("Parameter standard errors and Wald intervals unavailable: ",
                   info$status, ". Returning NA; inspect convergence, parameter bounds, and identifiability."),
            call. = FALSE)
  se
}

# Full centered finite-difference Hessian, including mixed derivatives.
frailty_information <- function(loglik, q, h) {
  n <- length(q)
  hessian <- matrix(0, n, n)
  value <- loglik(q)
  for (i in seq_len(n)) {
    ei <- numeric(n); ei[i] <- h[i]
    hessian[i, i] <- (loglik(q + ei) - 2 * value + loglik(q - ei)) / h[i]^2
    if (i > 1L) for (j in seq_len(i - 1L)) {
      ej <- numeric(n); ej[j] <- h[j]
      hessian[i, j] <- hessian[j, i] <-
        (loglik(q + ei + ej) - loglik(q + ei - ej) -
           loglik(q - ei + ej) + loglik(q - ei - ej)) / (4 * h[i] * h[j])
    }
  }
  fail <- function(status) list(covariance = matrix(NA_real_, n, n), status = status)
  if (any(!is.finite(hessian))) return(fail("non-finite observed information"))
  information <- -hessian
  factor <- tryCatch(chol(information), error = function(e) NULL)
  if (is.null(factor)) return(fail("observed information is not positive definite"))
  if (rcond(information) < sqrt(.Machine$double.eps))
    return(fail("observed information is numerically singular"))
  list(covariance = chol2inv(factor), status = "ok")
}

#-------------------------------------------------------------------------------
#' @title
#' Confidence Interval for the Optimal Estimated Parameters
#'
#' @description
#' The function provides the confidence interval for each estimated parameter, using the standard error
#' computed through another method and provided as second argument to the current function.
#'
#'
#' @param optimal_params Numerical vector of optimal estimated parameters. Its length is equal to the number of model parameters.
#' @param se_params Numerical vector containing the standard error associated to each estimated parameter.
#' @param level A numeric value representing the confidence level.
#' @param inference Optional inference metadata returned by params_se. When supplied,
#' constrained-parameter intervals are computed on log/logit scales and transformed back.
#'
#' @return A S3  object of class 'ParametersCI', composed of two numerical vector of length equal to the number of model parameters:
#' - ParamsCI_left: left confidence interval for each parameter
#' - ParamsCI_right: right confidence interval for each parameter
#' 
#' @keywords internal

params_CI <- function(optimal_params, se_params, level, inference = NULL){
  
  # Check both input variables have the same dimension
  if(length(optimal_params) != length(se_params))
    stop("'optimal_params' and 'se_params' have different length.")
  
  # Check level
  if(length(level) != 1L || !is.finite(level) || level >= 1 || level <= 0)
    stop("'level' should be between 0 and 1")
  
  # Extract information from input variables
  n_params <- length(optimal_params)
  
  # Compute critical z-score for the given confidence level
  alpha <- 1 - level
  z_critical <- stats::qnorm(1 - alpha / 2)  # Two-tailed
  
  # Confidence interval for the parameters
  params_CI_left <- params_CI_right <- rep(0, n_params)
  for(p in 1:n_params){
    params_CI_left[p] <- optimal_params[p] - z_critical * se_params[p]
    params_CI_right[p] <- optimal_params[p] + z_critical * se_params[p]
  }
  
  if (!is.null(inference)) {
    radius <- z_critical * sqrt(diag(inference$covariance_q))
    left_q <- inference$q - radius
    right_q <- inference$q + radius
    mu <- inference$mu_index
    positive <- inference$positive
    params_CI_left[mu] <- stats::plogis(left_q[mu])
    params_CI_right[mu] <- stats::plogis(right_q[mu])
    params_CI_left[positive] <- exp(left_q[positive])
    params_CI_right[positive] <- exp(right_q[positive])
  }

  params_CI <- list("ParamsCI_left" = params_CI_left,
                    "ParamsCI_right" = params_CI_right)
  class(params_CI) <- "ParametersCI"
  return (params_CI)
}
#-------------------------------------------------------------------------------
