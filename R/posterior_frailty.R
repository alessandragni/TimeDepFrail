#' @title Posterior Frailty Estimates
#'
#' @description
#' Extracts empirical Bayes posterior means for the full frailty or either component.
#'
#' @details
#' The full mean is \eqn{\hat Z_{jk}=\hat\alpha_j+\hat\epsilon_{jk}}. Values are on the fitted scale, without normalization by their maxima.
#' See [AdPaikModel()] for the model and joint posterior calculation.
#' Only one of `flag_eps` and `flag_alpha` may be `TRUE`.
#'
#' @param object A fitted `AdPaik` object returned by [AdPaikModel()].
#' @param flag_eps Logical. Select the interval-specific component \eqn{\epsilon_{jk}}.
#' @param flag_alpha Logical. Select the common component \eqn{\alpha_j}.
#'
#' @return Posterior means: a vector of length \eqn{N} with `flag_alpha = TRUE`,
#' or an \eqn{N\times L} matrix otherwise. Here \eqn{N} is the number of clusters
#' and \eqn{L} the number of intervals. Matrix rows correspond to `object$ClusterCodes`
#' and columns to intervals. With both flags `FALSE`, returns posterior means of
#' \eqn{Z_{jk}}; with `flag_eps = TRUE`, returns means of its interval-specific component.
#'
#' @seealso [post_frailty_var()], [post_frailty_confint()]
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
#' post_frailty_est(result)
#' }
#' 
post_frailty_est <- function(object, flag_eps = FALSE, flag_alpha = FALSE){
  
  if(flag_eps & flag_alpha)
    stop("Both flags cannot be TRUE at the same time.")
  else if(flag_eps & !flag_alpha){
    value = object$PosteriorFrailtyEstimates$eps
  } 
  else if(!flag_eps & flag_alpha){
    value = object$PosteriorFrailtyEstimates$alpha
  }
  else{
    value = object$PosteriorFrailtyEstimates$Z
  }
  return(value)
}



#_______________________________________________________________________________________________________________________


#' @title Posterior Frailty Variances
#'
#' @description
#' Extracts posterior variances for the full frailty or either component.
#'
#' @details
#' The full variance includes both component variances and twice their posterior covariance. These are variances of the latent frailties conditional on the data and fitted parameters, not sampling variances of the posterior means.
#' See [AdPaikModel()] for the model and joint posterior calculation.
#' Only one of `flag_eps` and `flag_alpha` may be `TRUE`.
#'
#' @param object A fitted `AdPaik` object returned by [AdPaikModel()].
#' @param flag_eps Logical. Select the interval-specific component \eqn{\epsilon_{jk}}.
#' @param flag_alpha Logical. Select the common component \eqn{\alpha_j}.
#'
#' @return Posterior variances: a vector of length \eqn{N} with `flag_alpha = TRUE`,
#' or an \eqn{N\times L} matrix otherwise. Here \eqn{N} is the number of clusters
#' and \eqn{L} the number of intervals. Matrix rows correspond to `object$ClusterCodes`
#' and columns to intervals. With both flags `FALSE`, returns posterior variances of
#' \eqn{Z_{jk}}; with `flag_eps = TRUE`, returns variances of its interval-specific component.
#'
#' @seealso [post_frailty_est()], [post_frailty_confint()]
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
#' post_frailty_var(result)
#' }
#' 
#' @export
post_frailty_var <- function(object, flag_eps = FALSE, flag_alpha = FALSE){
  
  if(flag_eps & flag_alpha)
    stop("Both flags cannot be TRUE at the same time.")
  else if(flag_eps & !flag_alpha){
    value = object$PosteriorFrailtyVariance$epsVar
  } 
  else if(!flag_eps & flag_alpha){
    value = object$PosteriorFrailtyVariance$alphaVar
  }
  else{
    value = object$PosteriorFrailtyVariance$ZVar
  }
  return(value)
}



#_______________________________________________________________________________________________________________________


#' @title
#' Posterior Frailty Estimates and Variances for the 'Adapted Paik et Al.'s Model'
#'
#' @param optimal_params Optimal parameters estimated by maximizing the log-likelihood function, through the constraint
#' multi-dimensional optmization method.
#' @param dataset Dataset containing all the covariates/regressors.
#' @param time_to_event Time-instant, in the follow-up, in which an individual faces the event or fails.
#' If an individual does not face the event in the follow-up, then the time-instant must assume a default value.
#' @param centre Individual group/cluster membership.
#' @param time_axis Temporal domain.
#'
#' @return S3 object of class 'PF.AdPaik' composed of two elements of different class:
#' - PosteriorFrailtyEst: S3 object of class 'PFE.AdPaik'.
#' - PosteriorFrailtyVar: S3 object of class 'PFV.AdPaik'.
#'
#' @keywords internal

post_frailty_internal <- function(optimal_params, dataset, time_to_event, centre, time_axis){
  
  # Extract information from input variables
  n_individuals <- dim(dataset)[1]
  R <- n_regressors <- dim(dataset)[2]
  L <- n_intervals <- length(time_axis) - 1
  n_params <- length(optimal_params)
  
  centre_codes <- levels(factor(centre))
  n_centres <- length(centre_codes)
  
  # Extract parameters from the vector
  phi <- optimal_params[1:L]
  betar <- optimal_params[(L + 1):(L + R)]
  mu1 <- optimal_params[(L + R + 1)]
  nu <- optimal_params[(L + R + 2)]
  gammak <- optimal_params[(L + R + 3) : n_params]
  
  # Compute other dataset related variables
  extraction_variables <- extract_event_data(dataset, time_to_event, centre, time_axis, phi, betar)
  N_ik <- extraction_variables$N_ik
  cum_hazard_group <- extraction_variables$cum_hazard_group
  
  # Exact finite-mixture moments; the prior mean constraint needs no rescaling.
  eps_frailty <- eps_frailty_var <- Z_frailty_var <- matrix(0, n_centres, n_intervals)
  alpha_eps_cov <- matrix(0, n_centres, n_intervals)
  alpha_frailty <- alpha_frailty_var <- numeric(n_centres)
  for (i in seq_len(n_centres)) {
    mix <- frailty_allocation(N_ik[i, ], cum_hazard_group[i, ],
                              mu1, nu, gammak, posterior = TRUE)
    moments <- frailty_allocation_moments(mix)
    alpha_frailty[i] <- moments$alpha
    alpha_frailty_var[i] <- moments$alphaVar
    eps_frailty[i, ] <- moments$eps
    eps_frailty_var[i, ] <- moments$epsVar
    Z_frailty_var[i, ] <- moments$ZVar
    alpha_eps_cov[i, ] <- moments$alphaEpsCov
  }
  Z_frailty <- eps_frailty + alpha_frailty

  post_frailty_est <- list("alpha" = alpha_frailty,
                           "eps" = eps_frailty,
                           "Z" = Z_frailty)
  class(post_frailty_est) <- "PFE.AdPaik"
  
  # Keep only sufficient statistics for posterior quantiles, not allocation grids.
  attr(post_frailty_est, "allocation_data") <- list(
    D = N_ik, A = cum_hazard_group, mu1 = mu1, nu = nu, gamma = gammak)

  post_frailty_var <- list("alphaVar" = alpha_frailty_var,
                           "epsVar" = eps_frailty_var,
                           "ZVar" = Z_frailty_var,
                           "alphaEpsCov" = alpha_eps_cov)
  class(post_frailty_var) <- "PFV.AdPaik"
  
  return_list <- list("PostFrailtyEst" = post_frailty_est,
                      "PostFrailtyVar" = post_frailty_var)
  class(return_list) <- "PF.AdPaik"
  
  return (return_list)
}

#-------------------------------------------------------------------------------
#' @title
#' Extracting Variables for Posterior Frailty Estimates Computation
#'
#' @description
#' Function for extracting from the dataset quantities necessary to the evaluation of the posterior
#' frailty estimates.
#'
#' @param dataset Dataset containing the covariates/regressors. Their numerosity is indicated with R.
#' @param time_to_event Time-instant in the follow-up in which an individual fails or faces the event.
#' If an individual does not face the event, the time-instant assumes a default value.
#' @param centre Categorical vector indicating the group/cluster membership. The number of distinct group is indicated with N.
#' @param time_axis Numerical vector of the temporal domain. Its length is (L+1), where L indicates the number of intervals of the time-domain.
#' @param phi Numerical vector of length L, of estimated baseline log-hazard.
#' @param betar Numerical vector of length R, of estimated regressors.
#'
#' @return S3 object of class 'EventData', composed of five elements. See details.
#'
#' @details
#' The S3 class obejct 'EventData' contains the variables necessary for the estimate of the posterior frailty and that can be extracted or
#' computed starting from the dataset.
#' - N_ik: matrix of dimension (N, L), containing the number of event in each interval k and group i.
#' - N_i: numerical vector of length L, with the number of event in each group i. It can be computed as: \eqn{N_i = \sum_{k=1}^L N_{ik}}.
#' - e_ijk: matrix of dimension (n_individuals, L) with the evaluation of the temporal integral, for each individual j, group i and interval k.
#' - cum_hazard_group: matrix of dimension (N, L), where each element in position (i,k) indicates the computed cumulative hazard for all individuals
#' belonging to group i and at interval k.
#' - sum_cum_hazard_group: numerical vector of length N, giving the sum of the computed cumulative hazard for all intervals k and for all individuals
#' belonging to group i.
#' It can be computed from the previous element, summing with respect to the interval k.
#' 
#' @keywords internal

extract_event_data <- function(dataset, time_to_event, centre, time_axis, phi, betar){
  
  # Extract information from input variables
  n_individuals <- dim(dataset)[1]
  n_regressors <- dim(dataset)[2]
  n_intervals <- length(time_axis) - 1
  
  centre_codes <- levels(factor(centre))
  n_centres <- length(centre_codes)
  
  # Compute the number of dropout students in each interval
  N_ik <- matrix(rep(0, n_intervals * n_centres), n_centres, n_intervals)
  for(i in 1:n_centres){
    indexes_centre <- which(centre == centre_codes[i])
    n_individuals_centre <- length(indexes_centre)
    counter <- rep(0, n_intervals)
    for(j in 1:n_individuals_centre){
      index_j <- indexes_centre[j]
      for(k in 1:n_intervals){
        if ((time_to_event[index_j] < time_axis[k+1]) &
            (time_to_event[index_j] >= time_axis[k]))
          counter[k] <- counter[k] + 1
      }
    }
    N_ik[i,] <- counter
  }
  
  # Use the same half-open event intervals as the fitted likelihood.
  N_i <- rowSums(N_ik)

  # Define the variable e_ijk
  e_ijk <- matrix(rep(0, n_individuals * n_intervals), n_individuals, n_intervals)
  for(j in 1:n_individuals){
    for(k in 1:n_intervals){
      e_ijk[j,k] <- time_int_eval(time_to_event[j], k, time_axis)
    }
  }
  
  # Define the cumulative hazard for all individuals
  cum_hazard_jk <- matrix(rep(0, n_individuals * n_intervals), n_individuals, n_intervals)
  for(j in 1:n_individuals){
    dataset_betar <- as.numeric(dataset[j,]) %*% betar
    for(k in 1:n_intervals){
      cum_hazard_jk[j,k] <- e_ijk[j,k] * exp(phi[k] + dataset_betar)
    }
  }
  
  # Define the cumulative hazard for each group
  cum_hazard_group <- matrix(rep(0, n_centres * n_intervals), n_centres, n_intervals)
  for(i in 1:n_centres){
    indexes_centre <- which(centre == centre_codes[i])
    n_individuals_group <- length(indexes_centre)
    for(k in 1:n_intervals)
      cum_hazard_group[i,k] <- sum(cum_hazard_jk[indexes_centre,k])
  }
  
  # Define the cumulative hazard for each faculty, time-independent
  sum_cum_hazard_group <- rep(0, n_centres)
  for(i in 1:n_centres){
    sum_cum_hazard_group[i] <- sum(cum_hazard_group[i,])
  }
  
  return_list <- list("N_ik" = N_ik,
                      "N_i" = N_i,
                      "e_ijk" = e_ijk,
                      "cum_hazard_group" = cum_hazard_group,
                      "sum_cum_hazard_group" = sum_cum_hazard_group)
  class(return_list) <- "EventData"
  
  return (return_list)
}
#-------------------------------------------------------------------------------
#' @title
#' Confidence Interval for Posterior Frailty Estimates
#'
#' @description
#' Function for computing the confidence interval for each posterior frailty estimates \eqn{\hat{Z}_{jk}}.
#'
#' @param post_frailty_est Posterior frailty estimates list.
#' @param n_centres Number of clusters/centres.
#' @param n_intervals Number of intervals of the time-domain. it is equal to the length of the tima_axis minus one.
#' @param level A numeric value representing the confidence level.
#'
#' @return S3 object of class 'PFCI.AdPaik' composed of two matrices of dimension (number groups, number of intervals):
#' - PostFrailtyCI_left: left confidence interval for each posterior frailty estimates
#' - PostFrailtyCI_right: right confidence interval for each each posterior frailty estimates
#'
#' @keywords internal

post_frailty_CI_internal <- function(post_frailty_est, n_centres, n_intervals, level){
  bounds <- frailty_posterior_quantiles(post_frailty_est, level)
  structure(list(PostFrailtyCI_left = matrix(bounds[, , 1], n_centres, n_intervals),
                 PostFrailtyCI_right = matrix(bounds[, , 2], n_centres, n_intervals)), class = "PFCI.AdPaik")
}



#_______________________________________________________________________________________________________________________


#' @title Posterior Frailty Intervals
#'
#' @description
#' Computes marginal empirical Bayes intervals for the full frailty or either component.
#'
#' @details
#' Intervals are quantiles of 10,000 draws from the joint posterior mixture,
#' conditional on the data and fitted parameters. They exclude parameter-estimation
#' uncertainty and are not simultaneous intervals across clusters or time.
#' Use `set.seed()` before the call for reproducibility. Only one component flag may
#' be `TRUE`; with both `FALSE`, intervals refer to \eqn{Z_{jk}}.
#' Older objects without allocation information must be refitted with [AdPaikModel()].
#' See that function for the model and posterior calculation.
#'
#' @param object A fitted `AdPaik` object returned by [AdPaikModel()].
#' @param level Nominal posterior probability between zero and one. Defaults to 0.95.
#' @param flag_eps Logical. Select the interval-specific component \eqn{\epsilon_{jk}}.
#' @param flag_alpha Logical. Select the common component \eqn{\alpha_j}.
#'
#' @return A numeric matrix with two columns containing the lower and upper
#' interval limits, named by their quantile probabilities. With `flag_alpha = TRUE`,
#' there is one row per cluster. Otherwise, there is one row per cluster and interval,
#' with all clusters in the first interval preceding those in the second, and so on.
#' Rows are labeled by cluster and, where applicable, interval.
#'
#' @seealso [post_frailty_est()], [post_frailty_var()]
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
#' post_frailty_confint(result)
#' }
#' 
#' @export
post_frailty_confint <- function(object, level = 0.95, flag_eps = FALSE, flag_alpha = FALSE) {

  if (flag_eps && flag_alpha) stop("Both flags cannot be TRUE at the same time.")
  component <- if (flag_alpha) "alpha" else if (flag_eps) "eps" else "Z"
  bounds <- frailty_posterior_quantiles(object$PosteriorFrailtyEstimates,
                                       level, component)
  if (flag_alpha) {
    ci_matrix <- cbind(bounds[, 1, 1], bounds[, 1, 2])
    rownames(ci_matrix) <- object$ClusterCodes
  } else {
    ci_matrix <- cbind(as.vector(bounds[, , 1]), as.vector(bounds[, , 2]))
    rownames(ci_matrix) <- paste0(rep(object$ClusterCodes, times = object$NIntervals),
      "_Interval_", rep(seq_len(object$NIntervals), each = object$NClusters))
  }
  colnames(ci_matrix) <- format_perc(c((1 - level) / 2, (1 + level) / 2), 3)
  ci_matrix
}

# Marginal empirical Bayes intervals from exact allocation-pair draws.
# Monte Carlo is used only here; point estimates and variances remain exact.
frailty_posterior_quantiles <- function(estimates, level, component = "Z", n_draws = 10000L) {
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("'level' must be between zero and one.")
  info <- attr(estimates, "allocation_data")
  if (is.null(info)) stop("Refit the model to obtain revised posterior frailty intervals.")
  L <- if (component == "alpha") 1L else ncol(info$D)
  result <- array(0, c(nrow(info$D), L, 2L))
  probs <- c((1 - level) / 2, (1 + level) / 2)
  for (i in seq_len(nrow(info$D))) {
    mix <- frailty_allocation(info$D[i, ], info$A[i, ], info$mu1,
                              info$nu, info$gamma, posterior = TRUE)
    for (k in seq_len(L)) {
      pair <- mix$pairs[[k]]
      at <- sample.int(length(pair$prob), n_draws, replace = TRUE, prob = pair$prob)
      draws <- numeric(n_draws)
      if (component != "eps")
        draws <- stats::rgamma(n_draws, mix$shape0 + pair$total[at], rate = mix$rate0)
      if (component != "alpha")
        draws <- draws + stats::rgamma(n_draws, mix$shape[k] + mix$D[k] - pair$r[at],
                                      rate = mix$rate[k])
      result[i, k, ] <- stats::quantile(draws, probs, names = FALSE)
    }
  }
  result
}

