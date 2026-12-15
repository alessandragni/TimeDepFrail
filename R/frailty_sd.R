#-------------------------------------------------------------------------------

#' @title Frailty Distribution Standard Deviation and Variance
#'
#' @description
#' Returns the fitted frailty distribution's standard deviation or variance in each interval.
#'
#' @details
#' With `flag_full = TRUE`, the variance is \eqn{\mu_1\nu+(1-\mu_1)\gamma_k}.
#' Otherwise, it is the interval-specific variance \eqn{(1-\mu_1)\gamma_k}.
#' Standard deviations are the square roots of these values.
#' These quantities describe between-cluster heterogeneity in the fitted model;
#' they are not posterior uncertainty measures for individual clusters. For those,
#' use [post_frailty_var()]. See [AdPaikModel()] for the model definition.
#'
#' @param object A fitted `AdPaik` object returned by [AdPaikModel()].
#' @param flag_full Logical. Include the common component if `TRUE` (the default).
#' @param flag_variance Logical. Return variances if `TRUE`, or standard deviations
#' if `FALSE` (the default).
#'
#' @return A numeric vector of length equal to the number of intervals, in time order.
#'
#' @seealso [plot_frailty_sd()], [post_frailty_var()]
#'
#' @export
#'
#' @examples
#' # A small example: six degree courses and three time intervals, with a
#' # reduced search budget to keep it fast. The analysis in the paper uses all
#' # courses, ten intervals, the default n_extrarun and several starts.
#' data(data_dropout)
#' data_small <- subset(data_dropout,
#'                      group %in% c("CosA", "CosB", "CosC", "CosD", "CosE", "CosF"))
#' formula <- time_to_event ~ Gender + CFUP + cluster(group)
#' time_axis <- c(1.0, 2.3, 4.3, 6.0)
#' eps <- 1e-10
#' categories_range_min <- c(-8, -2, eps, eps, eps)
#' categories_range_max <- c(-eps, 0.5, 1 - eps, 1, 10)
#' \donttest{
#' result <- AdPaikModel(formula, data_small, time_axis,
#'                       categories_range_min, categories_range_max, n_extrarun = 10)
#'
#' frailty_sd(result)
#' }
frailty_sd <- function(object, flag_full = TRUE, flag_variance = FALSE) {
  
  # Extract information from the object
  optimal_params <- object$OptimalParameters
  time_axis <- object$TimeDomain
  n_regressors <- object$NRegressors
  categories_range_min <- object$ParametersRange$ParametersRangeMin
  categories_range_max <- object$ParametersRange$ParametersRangeMax
  
  frailty_Sd_internal = frailty_Sd_internal(optimal_params, time_axis, n_regressors, 
                                            categories_range_min, categories_range_max, flag_full)
  
  if (flag_variance)
    return(frailty_Sd_internal$FrailtyVariance)
  else
    return(frailty_Sd_internal$FrailtyStandardDeviation)
  
}

#-------------------------------------------------------------------------------

#' @title
#' Internal Function for Frailty Standard Deviation for the 'Adapted Paik et Al.'s Model'
#'
#' @description
#' The function computes both the standard deviation and the variance of the time-dependent
#' frailty of the 'Adapted Paik et al.'s Model'.
#'
#' @param optimal_params Optimal parameter vector, estimated through multi-dimensional optimization of the log-likelihood function.
#' @param time_axis Partition of the temporal domain.
#' @param n_regressors Number of regressors of the dataset. This value must be provided to be able to correctly
#' compute the number of parameters of the model and, therefore, to check the dimension of the parameter vector.
#' @param categories_range_min Vector of minimum value (range) assumed by the parameters category.
#' @param categories_range_max Vector of maximum value (range) assumed by the parameters category.
#' @param flag_full Do we want to compute the full frailty standard deviation (second case)? If so, the flag must be TRUE,
#' otherwise (first case), FALSE.
#'
#' @return S3 class object 'FrailtyDispersion' containing both two numerical vectors of length equal to the number of intervals of the time-domain:
#' - FrailtyVariance
#' - FrailtyStandardDeviation
#'
#' @keywords internal
frailty_Sd_internal <- function(optimal_params, time_axis, n_regressors,
                                categories_range_min, categories_range_max,
                                flag_full) {
  
  # Extract information from input variables
  L <- n_intervals <- length(time_axis) - 1
  R <- n_regressors
  
  # Extract parameters from optimal vector
  mu1 <- optimal_params[L + R + 1]
  nu <- optimal_params[(L + 2 + R)]
  gammak <- optimal_params[(L + 3 + R):(2 * L + R + 2)]
  
  # For idenfiability purpose
  mu2 <- 1 - mu1
  
  # Compute the frailty variance and standard deviation
  variance <- sd <- rep(0, L)
  variance_k <- 0
  for (k in 1:L) {
    if (flag_full)
      variance_k <- mu1 * nu + mu2 * gammak[k]
    else
      variance_k <- mu2 * gammak[k]
    
    if (variance_k < 0) {
      msg <- paste('Negative frailty variance in position ', k, '.')
      stop(msg)
    }
    
    variance[k] <- variance_k
    sd[k] <- sqrt(variance[k])
  }
  
  return_list <- list("FrailtyVariance" = variance,
                      "FrailtyStandardDeviation" = sd)
  class(return_list) <- 'FrailtyDispersion'
  
  return(return_list)
}


