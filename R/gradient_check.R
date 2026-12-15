#-------------------------------------------------------------------------------
#' @title
#' First-Order Optimality Check at the Estimated Parameters
#'
#' @description
#' Evaluates the finite-difference gradient of the log-likelihood at the reported optimum,
#' to check numerically whether it satisfies the first-order optimality conditions of the
#' box-constrained maximization.
#'
#' @details
#' The gradient is computed by centered differences on the logit(mu1), log(nu), log(gamma)
#' scales, where every step stays inside the parameter space, and converted to the original
#' parameter scale by the chain rule. The step for transformed coordinate \eqn{q_i} is
#' \eqn{h \max(1, |q_i|)}.
#'
#' A parameter within 1e-5 * max(1, abs(parameter)) of a bound (the same tolerance used for
#' parameter inference) only needs a gradient that does not point back inside its range:
#' non-positive at a lower bound and non-negative at an upper bound. The projected gradient
#' equals the gradient for interior parameters and keeps only the component pointing inside
#' the range for parameters at a bound, so it is zero at a constrained stationary point.
#'
#' When the observed information of the parameters not at a bound is available (see
#' \code{params_se}), the relative distance to the optimum \eqn{g^\top H^{-1} g / n}, over
#' those \eqn{n} parameters, is also returned, as reported by \code{frailtypack}; it does not
#' depend on the parameter scale.
#'
#' @param loglik_q Function returning the log-likelihood at a transformed parameter vector.
#' @param optimal_params Numerical vector of optimal parameters, of length \eqn{n_p}.
#' @param params_range_min,params_range_max Numerical vectors of length \eqn{n_p} with the
#' parameter bounds.
#' @param inference Inference metadata returned as the 'inference' attribute of \code{params_se}.
#' @param labels Character vector of length \eqn{n_p} naming the parameters.
#' @param h Relative finite-difference step on the transformed scale.
#'
#' @return A list of class 'GradientCheck' with the gradient on the original and transformed
#' scales, the projected gradient, its maximum absolute component and Euclidean norm, the
#' parameters at their lower and upper bounds, the relative distance to the optimum
#' (NA when the information is unavailable) and the step used.
#'
#' @keywords internal

gradient_check <- function(loglik_q, optimal_params, params_range_min, params_range_max,
                           inference, labels, h = 1e-5){
  q <- inference$q
  step <- h * pmax(1, abs(q))
  gradient_q <- vapply(seq_along(q), function(i) {
    plus <- minus <- q
    plus[i] <- q[i] + step[i]
    minus[i] <- q[i] - step[i]
    (loglik_q(plus) - loglik_q(minus)) / (2 * step[i])
  }, numeric(1))

  jacobian <- rep(1, length(q))
  jacobian[inference$mu_index] <- optimal_params[inference$mu_index] *
    (1 - optimal_params[inference$mu_index])
  jacobian[inference$positive] <- optimal_params[inference$positive]
  gradient <- gradient_q / jacobian

  bounds <- near_bounds(optimal_params, params_range_min, params_range_max)
  projected <- gradient
  projected[bounds$lower] <- pmax(gradient[bounds$lower], 0)
  projected[bounds$upper] <- pmin(gradient[bounds$upper], 0)
  names(gradient) <- names(gradient_q) <- names(projected) <- labels

  # Relative distance over the parameters not at a bound, whose covariance is available.
  free <- setdiff(seq_along(q), c(bounds$lower, bounds$upper))
  relative_distance <- NA_real_
  if (length(free) && all(is.finite(inference$covariance_q[free, free])))
    relative_distance <- drop(crossprod(gradient_q[free],
                                        inference$covariance_q[free, free] %*% gradient_q[free])) /
      length(free)

  result <- list(Gradient = gradient,
                 GradientTransformed = gradient_q,
                 ProjectedGradient = projected,
                 MaxAbsGradient = max(abs(projected)),
                 WhichMax = labels[which.max(abs(projected))],
                 NormGradient = sqrt(sum(projected^2)),
                 AtLowerBound = labels[bounds$lower],
                 AtUpperBound = labels[bounds$upper],
                 RelativeDistance = relative_distance,
                 Step = h)
  class(result) <- "GradientCheck"
  result
}

# Indices of parameters at (or numerically near) their lower and upper bounds.
near_bounds <- function(params, params_range_min, params_range_max){
  tol <- 1e-5 * pmax(1, abs(params))
  lower <- which(params - params_range_min <= tol)
  upper <- setdiff(which(params_range_max - params <= tol), lower)
  list(lower = lower, upper = upper)
}

# Parameter names in the order of the parameter vector.
params_labels <- function(n_intervals, regressors){
  c(paste0("phi_", seq_len(n_intervals)), regressors, "mu1", "nu",
    paste0("gamma_", seq_len(n_intervals)))
}

# Lines describing a gradient check, shared by print() and summary().
format_gradient_check <- function(check){
  if (is.null(check))
    return("First-order check: not available (object fitted by an earlier version).")
  bound_labels <- c(if (length(check$AtLowerBound)) paste(check$AtLowerBound, "(lower)"),
                    if (length(check$AtUpperBound)) paste(check$AtUpperBound, "(upper)"))
  c("First-order check (finite-difference gradient at the optimum):",
    paste0("  Max |projected gradient|: ", format(signif(check$MaxAbsGradient, 3)),
           " (", check$WhichMax, "); Euclidean norm: ",
           format(signif(check$NormGradient, 3))),
    paste0("  Parameters at a bound: ",
           if (length(bound_labels)) paste(bound_labels, collapse = ", ") else "none"),
    paste0("  Relative distance to optimum g'H^-1g/n (parameters not at a bound): ",
           if (is.na(check$RelativeDistance)) "not available (observed information unavailable)"
           else format(signif(check$RelativeDistance, 3))))
}
