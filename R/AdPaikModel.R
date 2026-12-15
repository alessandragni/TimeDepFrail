#' @title Fit a Time-Dependent Shared Frailty Cox Model
#'
#' @description
#' Fits the adapted Paik model with piecewise-constant baseline hazards and
#' shared frailties that vary across time intervals. Returns parameter estimates,
#' uncertainty summaries, posterior frailty summaries, and optimization diagnostics.
#'
#' @param formula An additive formula such as `time ~ x1 + x2 + cluster(group)`.
#' Use column names for the response and covariates, with one `cluster()` term,
#' anywhere on the right-hand side, and at least one covariate. Interactions, inline transformations,
#' and `Surv()` responses are not supported. The numeric response encodes events
#' and administrative censoring as described in the Observation times and censoring
#' section of [AdPaikModel()].
#' @param data A data frame, or a matrix with named columns, containing the formula
#' variables. Supply complete observations; times and numeric covariates must be finite.
#' Characters use the first alphabetical level as reference; factors use the first
#' observed level in their supplied level order. Unused levels are dropped, and
#' ordered factors also use dummy contrasts. No separate intercept is fitted.
#' @param time_axis Strictly increasing, non-negative finite cut-points of length
#' \eqn{L+1}, defining \eqn{L} intervals. Each interval includes its left endpoint
#' and excludes its right endpoint. The last cut-point is the common administrative
#' censoring time; a response equal to or beyond it contributes exposure but no event.
#' @param categories_range_min,categories_range_max Numeric vectors of length five
#' giving finite lower and upper search bounds in this order:
#' baseline log-hazards, regression coefficients, \eqn{\mu_1}, \eqn{\nu}, and
#' \eqn{\gamma_k}. Each bound applies to every parameter in its category.
#' Choose lower bounds below the corresponding upper bounds, keep the entire
#' \eqn{\mu_1} range strictly inside \eqn{(0,1)}, and use strictly positive bounds
#' for \eqn{\nu} and \eqn{\gamma_k}. Baseline bounds are on the log-hazard scale.
#' @param n_extrarun Additional runs allowed beyond the number of parameters in
#' each coordinate-search phase. Accepted boundary flips start new phases with
#' fresh budgets. Defaults to 150.
#' @param tol_ll Stopping tolerance on the absolute difference between the current
#' run's log-likelihood and the best previous value within the phase. Defaults to
#' `1e-8`. Meeting this tolerance does not by itself establish stationarity.
#' @param tol_optimize Tolerance passed to [stats::optimize()] for each
#' one-dimensional maximization.
#' @param h_dd Base finite-difference step for the full observed information matrix
#' on the transformed parameter scale. Coordinate \eqn{i} uses the step
#' \eqn{h_{dd}\max(1,|q_i|)}, where \eqn{q_i} is the transformed parameter.
#' @param verbose Logical. Print detailed progress messages if `TRUE`.
#' @param print_previous_ll_values A two-element vector: whether to print recent
#' log-likelihood values, and how many to print. Defaults to `c(TRUE, 3)`.
#' @param n_starts Number of starts. The first draws all parameters uniformly
#' within their bounds; further starts keep the best baseline and regression
#' estimates and redraw the frailty parameters. Returns the fit with the highest
#' log-likelihood. Several starts are recommended for final analyses.
#' @param n_cores Number of further starts per round. Starts run in parallel where
#' forking is available, and sequentially on Windows. The best fit is updated after
#' each round, so results depend on both `n_starts` and `n_cores`. With these settings
#' fixed, use `set.seed()` for reproducible initialization and posterior intervals.
#'
#' @section Observation times and censoring:
#' Include subjects at risk at the first cut-point. An event time within the fitted
#' domain is assigned to its left-closed, right-open interval; an event at an
#' internal cut-point belongs to the interval beginning there. For subjects without
#' an event, encode a response equal to or greater than the final cut-point.
#' For example, with follow-up ending at 6, a response of 6.1 encodes censoring at 6
#' and does not extend exposure. A response of exactly 6 is also treated as censored.
#' There is no event-status or entry-time argument: censoring before the common
#' end of follow-up and subject-specific delayed entry are not supported.
#'
#' Use a scientifically meaningful partition, or use a time-independent model's
#' baseline hazard to guide cut-points. Intervals with few events provide little
#' information about interval-specific heterogeneity; consider merging them.
#'
#' @section Model and posterior inference:
#' For cluster \eqn{j} and interval \eqn{k}, \eqn{Z_{jk}=\alpha_j+\epsilon_{jk}}.
#' The independent prior components have shape-rate distributions
#' \eqn{\alpha_j\sim\mathrm{Gamma}(\mu_1/\nu,1/\nu)} and
#' \eqn{\epsilon_{jk}\sim\mathrm{Gamma}((1-\mu_1)/\gamma_k,1/\gamma_k)}.
#' Thus \eqn{E(Z_{jk})=1}; [frailty_sd()] summarizes the fitted frailty distribution.
#' The parameter vector is ordered as \eqn{(\boldsymbol\phi,\boldsymbol\beta,
#' \mu_1,\nu,\boldsymbol\gamma)}, with block lengths \eqn{(L,R,1,1,L)}, where
#' \eqn{R} counts regression coefficients after categorical encoding.
#'
#' Posterior means and variances are computed from the joint allocation mixture,
#' conditional on the data and fitted parameters. The two components are generally
#' dependent a posteriori. Writing \eqn{D_j} for the cluster's data and suppressing
#' the conditioning on fitted parameters,
#' \deqn{\mathrm{Var}(Z_{jk}\mid D_j)=\mathrm{Var}(\alpha_j\mid D_j)+
#' \mathrm{Var}(\epsilon_{jk}\mid D_j)+2\mathrm{Cov}(\alpha_j,\epsilon_{jk}\mid D_j).}
#' Posterior intervals use simulated mixture quantiles. They are marginal empirical
#' Bayes intervals, exclude parameter-estimation uncertainty, and do not form a
#' joint interval for a cluster's trajectory. Frailties are reported without
#' normalizing by their maxima.
#'
#' @section Optimization and diagnostics:
#' Coordinate searches maximize one parameter at a time using [stats::optimize()].
#' A boundary flip tries the opposite bound for an interval-specific frailty
#' parameter while reoptimizing its baseline log-hazard. If the likelihood improves
#' by more than `tol_ll`, coordinate searches resume. At most \eqn{L} boundary-flip
#' rounds are attempted per start.
#'
#' Inspect `Status`, `GradientCheck`, and boundary estimates in [summary.AdPaik()].
#' A small projected gradient supports approximate first-order stationarity within
#' the bounds, not global optimality. Check sensitivity to starts and search bounds.
#' A small \eqn{\gamma_k} implies little interval-specific variance, but common
#' frailty variance remains; an upper-bound estimate does not imply absence of
#' heterogeneity.
#'
#' Standard errors use the full observed information matrix. Parameters at search
#' bounds are held fixed and receive `NA` standard errors; inference for the other
#' parameters is conditional on those values. An unavailable information matrix
#' produces a warning and `NA` standard errors.
#'
#' @return An object of class `AdPaik`. Prefer the extractors listed under See Also
#' for routine use. Its components are:
#' * `formula`, `dataset`: the input formula and original columns used in the fit.
#' * `Regressors`, `NRegressors`: names and number of coefficients after categorical encoding.
#' * `ClusterVariable`, `ClusterCodes`, `NClusters`: the grouping column, cluster labels,
#'   and number of clusters.
#' * `TimeDomain`, `NIntervals`, `NObservations`: cut-points, number of intervals,
#'   and number of subjects.
#' * `NParameters`, `ParametersCategories`: the total \eqn{2L+R+2} and the five block lengths.
#' * `ParametersRange`: expanded bounds in `ParametersRangeMin` and `ParametersRangeMax`.
#' * `OptimalParameters`, `Loglikelihood`, `AIC`: selected estimates, log-likelihood,
#'   and Akaike information criterion.
#' * `Status`: whether the final phase of the selected start met the stopping tolerance.
#' * `NRun`: runs across all phases of that start, possibly exceeding one phase's budget.
#' * `StandardErrorParameters`: standard errors, with `NA` for unavailable values.
#' * `ParametersCI`: 95% parameter limits in `ParamsCI_left` and `ParamsCI_right`.
#' * `ParameterInference`: covariance matrices on original and transformed scales,
#'   transformed parameters, transformation indices, inference status, and indices
#'   of parameters held fixed (`fixed`).
#' * `BaselineHazard`: fitted hazards \eqn{\exp(\hat\phi_k)}. See [bas_hazard()] for
#'   optional normalization and handling of older saved objects.
#' * `FrailtyDispersion`: fitted distribution variances and standard deviations by interval.
#' * `PosteriorFrailtyEstimates`: `alpha` (length \eqn{N}) and `eps`, `Z`
#'   (\eqn{N\times L} matrices), where \eqn{N} is the number of clusters.
#' * `PosteriorFrailtyVariance`: `alphaVar` (length \eqn{N}), and `epsVar`, `ZVar`,
#'   `alphaEpsCov` (\eqn{N\times L} matrices).
#' * `PosteriorFrailtyCI`: 95% empirical Bayes limits for \eqn{Z_{jk}}, in
#'   `PostFrailtyCI_left` and `PostFrailtyCI_right` (\eqn{N\times L} matrices).
#' * `Starts`: start number, round, type, seed, log-likelihood, run count,
#'   stopping status, accepted flips (`Flips`), and selection indicator (`Best`).
#' * `GradientCheck`: gradients on original and transformed scales (`Gradient`,
#'   `GradientTransformed`), the projected gradient (`ProjectedGradient`), its maximum
#'   absolute component (`MaxAbsGradient`, `WhichMax`) and Euclidean norm
#'   (`NormGradient`), boundary indices (`AtLowerBound`, `AtUpperBound`), the relative
#'   distance diagnostic (`RelativeDistance`, or `NA`), and relative step (`Step`).
#'
#' @seealso [summary.AdPaik()], [coef.AdPaik()], [confint.AdPaik()], [bas_hazard()],
#' [post_frailty_est()], [post_frailty_var()], [post_frailty_confint()],
#' [survivalAdPaik()], [AdPaik_1D()]
#'
#' @references
#' Paik, M. C., Tsai, W.-Y. and Ottman, R. (1994). Multivariate survival analysis
#' using piecewise gamma frailty. *Biometrics*, 50, 975-988.
#'
#' Wintrebert, C. M. A., Putter, H., Zwinderman, A. H. and van Houwelingen, J. C.
#' (2004). Centre-effect on survival after bone marrow transplantation: application
#' of time-dependent frailty models. *Biometrical Journal*, 46(5), 512-525.
#' \doi{10.1002/bimj.200310051}
#'
#' @export
#'
#' @examples
#' # A small example: six degree courses and three time intervals, with a
#' # reduced search budget to keep it fast.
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
#' summary(result)
#' }
#'
#' # The analysis in the paper uses all courses, ten intervals, the default
#' # search budget and 37 starts in rounds of 9 (about 20 minutes on 9 cores):
#' # time_axis <- c(1.0, 1.4, 1.8, 2.3, 3.1, 3.8, 4.3, 5.0, 5.5, 5.8, 6.0)
#' # result <- AdPaikModel(formula, data_dropout, time_axis,
#' #                       categories_range_min, categories_range_max,
#' #                       n_starts = 37, n_cores = 9)

AdPaikModel <- function(formula, data, time_axis,
                        categories_range_min, categories_range_max,
                        n_extrarun = 150, tol_ll = 1e-8, tol_optimize = 1e-6, h_dd = 1e-3,
                        verbose = FALSE, print_previous_ll_values = c(TRUE, 3),
                        n_starts = 1, n_cores = 1){
  level = 0.95
  if (verbose) message("Adapted Paik et al.'s Model:")
  
  # Check all input variables are provided
  if(missing(categories_range_max))
    stop("At least one input variable is missing, with no default.")
  
  # Check the multi-start arguments
  if (length(n_starts) != 1L || !is.finite(n_starts) || n_starts < 1 || n_starts != round(n_starts))
    stop("'n_starts' must be a positive integer.")
  if (length(n_cores) != 1L || !is.finite(n_cores) || n_cores < 1 || n_cores != round(n_cores))
    stop("'n_cores' must be a positive integer.")

  # Check time_axis vector
  check.time_axis(time_axis)
  
  # Check elements of the dataset
  check.dataset(data)
  
  # Check variables of formula are contained in dataset
  check.formula_terms(formula, data)
  
  # Extract elements of the formula object
  formula_variables <- all.vars(formula)
  
  # Extract position of cluster
  special <- c("cluster")
  terms_object <- terms(formula, specials = special, data = data)
  cluster_index <- attr(terms_object, "specials")$cluster
  parts <- formula_parts(formula, data)
  cluster_name <- parts$cluster
  
  # Extract response (time_to_event)
  response <- parts$response
  
  # Extract covariates
  covariates <- parts$covariates
  
  # Create variables of the right structure: time_to_event, centre, dataset
  time_to_event <- as.numeric(data[,response])
  n_individuals <- length(time_to_event)
  
  centre <- data[,cluster_name]
  centre_codes <- levels(factor(centre))
  n_centres <- length(centre_codes)
  
  # Use the same categorical contrasts for fitting, slices and prediction.
  dataset <- adpaik_design_matrix(data, covariates)
  new_covariates <- colnames(dataset)
  
  # Extract information about n_regressors (R), n_intervals (L), n_individuals,
  # n_groups (N), n_params (P), n_run
  n_individuals <- dim(dataset)[1]
  n_regressors <- dim(dataset)[2]
  n_intervals <- length(time_axis) - 1
  n_params <- 2 * n_intervals + n_regressors + 2
  n_run <- n_params + n_extrarun
  
  # Define vector of categories for Adapted Paik et al.'s Model
  params_categories <- c(n_intervals, n_regressors, 1, 1, n_intervals)
  n_categories <- length(params_categories)
  
  # Check the correctness of provided range categories
  check.categories_params(n_categories, categories_range_min, categories_range_max)
  
  # Generate extended vector of parameters ranges
  params_range_min <- params_range_max <- c()
  for(c in 1: n_categories){
    n_params_in_c <- params_categories[c]
    params_range_min <- c(params_range_min, rep(categories_range_min[c], n_params_in_c))
    params_range_max <- c(params_range_max, rep(categories_range_max[c], n_params_in_c))
  }
  params_range <- list("ParametersRangeMin" = params_range_min,
                       "ParametersRangeMax" = params_range_max)
  class(params_range) <- "ParametersRange"
  
  # Build the matrices e_{ijk} and d_{ijk}
  e_matrix <- matrix(rep(0, n_intervals * n_individuals), n_individuals, n_intervals)
  dropout_matrix <- matrix(rep(0, n_intervals * n_individuals), n_individuals, n_intervals)
  for(j in 1:n_individuals){
    for(k in 1:n_intervals){
      e_matrix[j,k] <- time_int_eval(time_to_event[j], k, time_axis)
      
      if ((time_to_event[j] < time_axis[k+1]) & (time_to_event[j] >= time_axis[k])){
        dropout_matrix[j,k] <- 1
      }
    }
  }
  
  # Initialize the vector of parameters and maximize the log-likelihood
  params <- rep(0, n_params)
  for (p in 1:n_params){
    params[p] <- runif(1, params_range_min[p], params_range_max[p])
  }
  fit <- AdPaik_fit_start(params, params_range_min, params_range_max, n_run,
                          dataset, centre, time_axis, dropout_matrix, e_matrix,
                          tol_ll, tol_optimize, verbose, print_previous_ll_values)
  starts <- data.frame(Start = 1L, Round = 0L, Type = "random", Seed = NA_integer_,
                       Loglikelihood = fit$Loglikelihood, NRun = fit$NRun, Status = fit$Status,
                       Flips = fit$Flips, Best = TRUE)

  # Further starts: keep the baseline log-hazards and regression coefficients of the
  # best fit so far and redraw the frailty parameters, in rounds of n_cores starts
  if (n_starts > 1) {
    frailty_index <- (n_intervals + n_regressors + 1):n_params
    seeds <- sample.int(.Machine$integer.max, n_starts - 1)
    rounds <- split(seq_len(n_starts - 1), ceiling(seq_len(n_starts - 1) / n_cores))
    for (round in seq_along(rounds)) {
      if (verbose) message(paste("Multi-start round", round, "of", length(rounds)))
      best_params <- fit$Params
      restart <- function(k) {
        set.seed(seeds[k])
        start_params <- best_params
        start_params[frailty_index] <- runif(length(frailty_index), params_range_min[frailty_index],
                                             params_range_max[frailty_index])
        AdPaik_fit_start(start_params, params_range_min, params_range_max, n_run,
                         dataset, centre, time_axis, dropout_matrix, e_matrix,
                         tol_ll, tol_optimize)
      }
      round_fits <- run_starts(rounds[[round]], restart, n_cores)
      for (i in seq_along(round_fits)) {
        k <- rounds[[round]][i]
        starts <- rbind(starts, data.frame(Start = k + 1L, Round = round, Type = "frailty redraw",
                                           Seed = seeds[k], Loglikelihood = round_fits[[i]]$Loglikelihood,
                                           NRun = round_fits[[i]]$NRun, Status = round_fits[[i]]$Status,
                                           Flips = round_fits[[i]]$Flips, Best = FALSE))
        if (round_fits[[i]]$Loglikelihood > fit$Loglikelihood) fit <- round_fits[[i]]
      }
    }
    starts$Best <- seq_len(nrow(starts)) == which.max(starts$Loglikelihood)
  }
  status <- fit$Status
  optimal_params <- fit$Params
  optimal_loglikelihood <- fit$Loglikelihood

  # Compute the standard error from the Hessian matrix
  if (verbose) message(paste("Compute parameters standard error"))
  params_se <- params_se(optimal_params, params_range_min, params_range_max,
                         dataset, centre, time_axis, dropout_matrix, e_matrix, h_dd)
  
  # Compute parameters confidence interval
  if (verbose) message(paste("Compute parameters confidence interval"))
  parameter_inference <- attr(params_se, "inference")
  params_se <- as.numeric(params_se)
  params_CI <- params_CI(optimal_params, params_se, level, parameter_inference)

  # Check the first-order optimality conditions at the optimum
  if (verbose) message(paste("Compute first-order optimality check"))
  loglik_q <- function(q) {
    p <- q
    p[parameter_inference$mu_index] <- stats::plogis(q[parameter_inference$mu_index])
    p[parameter_inference$positive] <- exp(q[parameter_inference$positive])
    ll_AdPaik_eval(p, dataset, centre, time_axis, dropout_matrix, e_matrix)
  }
  first_order_check <- gradient_check(loglik_q, optimal_params, params_range_min, params_range_max,
                                   parameter_inference, params_labels(n_intervals, new_covariates))
  
  # Compute baseline hazard step-function
  if (verbose) message(paste("Compute baseline hazard step function"))
  bas_hazard <- bas_hazard_internal(optimal_params, time_axis)
  
  # Compute frailty standard deviation
  if (verbose) message(paste("Compute frailty standard deviation"))
  frailty_dispersion <- frailty_Sd_internal(optimal_params, time_axis, n_regressors,
                                            categories_range_min, categories_range_max, TRUE)
  
  # Compute posterior frailty estimates
  if (verbose) message(paste("Compute posterior frailty estimates"))
  post_frailty_estimates <- post_frailty_internal(optimal_params, dataset, time_to_event, centre, time_axis)
  post_frailty_est <- post_frailty_estimates$PostFrailtyEst
  post_frailty_var <- post_frailty_estimates$PostFrailtyVar
  
  # Compute posterior frailty estimates confidence interval
  if (verbose) message(paste("Compute posterior frailty estimates confidence interval"))
  post_frailty_CI <- post_frailty_CI_internal(post_frailty_est, n_centres, n_intervals, level)

  # Akaike Information Criterium
  AIC = 2 * n_params - 2 * optimal_loglikelihood
  
  # Object to return
  return_list <- list("formula" = formula,
                      "dataset" = data[, formula_variables, drop = FALSE],
                      "Regressors" = new_covariates,
                      "NRegressors" = n_regressors,
                      "ClusterVariable" = cluster_name,
                      "NClusters" = n_centres,
                      "ClusterCodes" = centre_codes,
                      "TimeDomain" = time_axis,
                      "NIntervals" = n_intervals,
                      "NObservations" = n_individuals,
                      "NParameters" = n_params,
                      "ParametersCategories" = params_categories,
                      "ParametersRange" = params_range,
                      "Loglikelihood" = optimal_loglikelihood,
                      "AIC" = AIC,
                      "Status" = status,
                      "NRun" = fit$NRun,
                      "OptimalParameters" = optimal_params,
                      "StandardErrorParameters" = params_se,
                      "ParametersCI" = params_CI,
                      "BaselineHazard" = bas_hazard,
                      "FrailtyDispersion" = frailty_dispersion,
                      "PosteriorFrailtyEstimates" = post_frailty_est,
                      "PosteriorFrailtyVariance" = post_frailty_var,
                      "PosteriorFrailtyCI" = post_frailty_CI,
                      "ParameterInference" = parameter_inference,
                      "GradientCheck" = first_order_check,
                      "Starts" = starts)
  class(return_list) <- "AdPaik"
  
  # Return list of results
  return (return_list)
}


#-------------------------------------------------------------------------------
#' @title
#' Coordinate Ascent of the 'Adapted Paik et al.'s Model' Log-Likelihood
#'
#' @description
#' Maximizes the log-likelihood from a given starting point by repeated one-dimensional
#' maximizations with respect to one parameter at a time (runs), as described in
#' \code{AdPaikModel}. The first \eqn{n_p} runs use cyclic orders of the parameters and
#' the following ones random permutations, drawn from the current random number stream.
#'
#' @param params Numerical vector of length \eqn{n_p} with the starting point.
#' @param params_range_min,params_range_max Numerical vectors of length \eqn{n_p} with
#' the parameter bounds.
#' @param n_run Maximum number of runs.
#' @param dataset,centre,time_axis,dropout_matrix,e_matrix Data and design quantities,
#' as in \code{ll_AdPaik_eval}.
#' @param tol_ll,tol_optimize,verbose,print_previous_ll_values As in \code{AdPaikModel}.
#'
#' @return A list with the parameters maximizing the log-likelihood over the runs (Params),
#' their log-likelihood (Loglikelihood), whether the log-likelihood tolerance was met
#' (Status) and the number of runs performed (NRun).
#'
#' @keywords internal

AdPaik_coordinate_ascent <- function(params, params_range_min, params_range_max, n_run,
                                     dataset, centre, time_axis, dropout_matrix, e_matrix,
                                     tol_ll, tol_optimize, verbose = FALSE,
                                     print_previous_ll_values = c(FALSE, 3)){
  n_params <- length(params)

  # Build the matrix containing the order according to which the log-likelihood function is
  # optimized at each run
  RunIndexes <- matrix(rep(0, n_run * n_params), n_run, n_params)
  for(i in 1:n_run){
    if(i <= n_params){    # Set the matrix to the ordered coefficient indexes
      actual_p <- (i-1)
      for(j in 1:n_params){
        actual_p <- actual_p + 1
        if(actual_p > n_params)
          actual_p <- 1
        
        RunIndexes[i,j] <- actual_p
      }
    }
    else{   # If exceed the number of parameters, set to casual values
      RunIndexes[i,] <- sample(seq(1, n_params), n_params, replace = FALSE)
    }
  }
  
  # Vector for the used and remaining indexes
  RemainingIndexes <- seq(1, n_params, 1)
  UsedIndexes <- c()
  
  # Matrix containing the optimized parameters and log-likelihood at each run
  global_optimal_params <- matrix(rep(0, n_run * n_params), n_run, n_params)
  global_optimal_loglikelihood <- rep(0, n_run)
  
  # Optimize the log-likelihood function
  if (verbose) message("Start log-likelihood optimization ... ")
  r <- 1                                                # Set the actual run
  actual_tol_ll <- Inf                                  # Always perform the first optimization run
  ll_optimal <- -1e100                                  # Set initial value of the optimized log-likelihood to small value
  optimal_run <- 1                                      # Set initial value for optimal_run
  
  # Change the warnings set to ignore warnings in the optimization phase
  # old_warnings <- getOption("warn")
  # suppressWarnings()
  
  while(r <= n_run & actual_tol_ll > tol_ll){
    if (verbose) message(paste("Run ", r))
    
    # Select ordered indexes for current run
    RemainingIndexes <- RunIndexes[r,]
    UsedIndexes <- c()
    
    while(length(RemainingIndexes) != 0){
      # Select current index
      index_to_vary <- RemainingIndexes[1]
      PosIndex <- which(RemainingIndexes == index_to_vary)
      
      # Update remaining and used indexes
      RemainingIndexes <- RemainingIndexes[-PosIndex]
      UsedIndexes <- c(UsedIndexes,index_to_vary)
      
      # Optimize the log-likelihood wrt indicated index index_to_vary
      result_optimize <- suppressWarnings(
        optimize(ll_AdPaik_1D,
                 c(params_range_min[index_to_vary], params_range_max[index_to_vary]),
                 maximum = TRUE, tol = tol_optimize,
                 index_to_vary, params, dataset, centre,
                 time_axis, dropout_matrix, e_matrix)
        )
      
      params[index_to_vary] <- result_optimize$maximum
    }
    
    global_optimal_params[r,] <- params
    global_optimal_loglikelihood_run <- ll_AdPaik_eval(params, dataset, centre, time_axis, dropout_matrix, e_matrix)
    global_optimal_loglikelihood[r] <- global_optimal_loglikelihood_run
    
    # Check meaningfulness of the global_optimal_loglikelihood
    if(is.nan(global_optimal_loglikelihood_run))
      stop("NaN value for the optimal log-likelihood value.")
    
    # Print previous values of the log-likelihood function
    if(print_previous_ll_values[1]){
      n_previous <- print_previous_ll_values[2]
      if(r < n_previous)
        if (verbose) message(paste(" Global log-likelihood: ", global_optimal_loglikelihood[1:r]))
      else
        if (verbose) message(paste(" Global log-likelihood: ", global_optimal_loglikelihood[(r - n_previous + 1):r]))
    }
    
    # Update conditions in while loop
    actual_tol_ll <- abs(ll_optimal - global_optimal_loglikelihood_run)
    if(ll_optimal < global_optimal_loglikelihood_run){
      ll_optimal <- global_optimal_loglikelihood_run
      optimal_run <- r
    }
    r <- r + 1
  }
  if (verbose) message(paste("... End optimization"))
  # Report the stopping criterion, including when it is met on the last run.
  status <- is.finite(actual_tol_ll) && actual_tol_ll <= tol_ll
  

  list(Params = global_optimal_params[optimal_run,],
       Loglikelihood = global_optimal_loglikelihood[optimal_run],
       Status = status,
       NRun = r - 1)
}

#-------------------------------------------------------------------------------
#' @title
#' One Start of the 'Adapted Paik et al.'s Model' Maximization
#'
#' @description
#' Runs the coordinate-wise search from a starting point and then alternates boundary flips
#' (\code{AdPaik_boundary_flip}) and coordinate-wise searches, for at most L flip rounds.
#' Each resumed search has a fresh run budget. Rounds stop when no flip increases the
#' log-likelihood by more than \code{tol_ll}.
#'
#' @inheritParams AdPaik_coordinate_ascent
#'
#' @return The list returned by \code{AdPaik_coordinate_ascent} for the final search, with
#' NRun counting the runs of all the searches and Flips the number of accepted flips.
#'
#' @keywords internal

AdPaik_fit_start <- function(params, params_range_min, params_range_max, n_run,
                             dataset, centre, time_axis, dropout_matrix, e_matrix,
                             tol_ll, tol_optimize, verbose = FALSE,
                             print_previous_ll_values = c(FALSE, 3)){
  fit <- AdPaik_coordinate_ascent(params, params_range_min, params_range_max, n_run,
                                  dataset, centre, time_axis, dropout_matrix, e_matrix,
                                  tol_ll, tol_optimize, verbose, print_previous_ll_values)
  n_run_total <- fit$NRun
  flips <- 0L
  # Each accepted flip increases the log-likelihood, so a few rounds suffice; the cap only
  # guards against cycling between numerically equivalent solutions.
  for (round in seq_len(length(time_axis) - 1L)) {
    flip <- AdPaik_boundary_flip(fit$Params, fit$Loglikelihood, params_range_min, params_range_max,
                                 dataset, centre, time_axis, dropout_matrix, e_matrix,
                                 tol_ll, tol_optimize)
    if (flip$NFlips == 0L) break
    if (verbose) message(paste("Boundary flip of", paste(flip$Flipped, collapse = ", "),
                               ": log-likelihood", round(flip$Loglikelihood, 4)))
    new_fit <- AdPaik_coordinate_ascent(flip$Params, params_range_min, params_range_max, n_run,
                                        dataset, centre, time_axis, dropout_matrix, e_matrix,
                                        tol_ll, tol_optimize, verbose, print_previous_ll_values)
    n_run_total <- n_run_total + new_fit$NRun
    if (new_fit$Loglikelihood < flip$Loglikelihood) {
      # Keep the flipped point if the search did not improve on it
      new_fit$Params <- flip$Params
      new_fit$Loglikelihood <- flip$Loglikelihood
    }
    flips <- flips + flip$NFlips
    fit <- new_fit
  }
  fit$NRun <- n_run_total
  fit$Flips <- flips
  fit
}

#-------------------------------------------------------------------------------
#' @title
#' Boundary Flip of the Interval-Specific Frailty Parameters
#'
#' @description
#' For each \eqn{\gamma_k} at a bound of its range (with the tolerance of \code{near_bounds}),
#' sets it to the opposite bound and maximizes the log-likelihood with respect to \eqn{\phi_k},
#' through \code{optimize()}. The move is accepted if it increases the log-likelihood by more
#' than \code{tol_ll}; the intervals are processed in order, each from the current point.
#'
#' As \eqn{\gamma_k \to 0}, \eqn{\epsilon_{jk}} tends to the constant \eqn{\mu_2}; as
#' \eqn{\gamma_k \to \infty}, it converges in distribution to zero, although its
#' mean remains fixed and its variance diverges. Neither limit removes common frailty.
#' A shift of \eqn{\phi_k} can partly compensate for the change, motivating this joint
#' move when coordinate-wise searches settle in different boundary regimes.
#'
#' @inheritParams AdPaik_coordinate_ascent
#' @param loglik Log-likelihood at \code{params}.
#'
#' @return A list with the parameters (Params), their log-likelihood (Loglikelihood), the number
#' of accepted flips (NFlips) and the labels of the flipped parameters (Flipped).
#'
#' @keywords internal

AdPaik_boundary_flip <- function(params, loglik, params_range_min, params_range_max,
                                 dataset, centre, time_axis, dropout_matrix, e_matrix,
                                 tol_ll, tol_optimize){
  n_intervals <- length(time_axis) - 1L
  gamma_index <- length(params) - n_intervals + seq_len(n_intervals)
  flipped <- character()
  for (k in seq_len(n_intervals)) {
    g <- gamma_index[k]
    bounds <- near_bounds(params, params_range_min, params_range_max)
    if (g %in% bounds$lower) target <- params_range_max[g]
    else if (g %in% bounds$upper) target <- params_range_min[g]
    else next
    candidate <- params
    candidate[g] <- target
    result_optimize <- suppressWarnings(
      optimize(ll_AdPaik_1D, c(params_range_min[k], params_range_max[k]),
               maximum = TRUE, tol = tol_optimize,
               k, candidate, dataset, centre, time_axis, dropout_matrix, e_matrix))
    candidate[k] <- result_optimize$maximum
    candidate_ll <- ll_AdPaik_eval(candidate, dataset, centre, time_axis, dropout_matrix, e_matrix)
    if (is.finite(candidate_ll) && candidate_ll > loglik + tol_ll) {
      params <- candidate
      loglik <- candidate_ll
      flipped <- c(flipped, paste0("gamma_", k))
    }
  }
  list(Params = params, Loglikelihood = loglik, NFlips = length(flipped), Flipped = flipped)
}

# Runs fun(k) for each k in 'index', forking up to n_cores processes where possible.
# Each start sets its own seed, so the results do not depend on how they are executed;
# the caller's random number stream is restored afterwards.
run_starts <- function(index, fun, n_cores){
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    seed_state <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", seed_state, envir = globalenv()), add = TRUE)
  }
  if (n_cores > 1 && .Platform$OS.type != "windows")
    # Failures are reported below; mclapply's own warning would only repeat them
    fits <- suppressWarnings(parallel::mclapply(index, fun, mc.cores = n_cores, mc.preschedule = FALSE))
  else
    fits <- lapply(index, fun)
  # mclapply returns errors as "try-error" objects, and NULL for a process that died
  failed <- vapply(fits, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(failed))
    stop("A multi-start fit failed: ",
         paste(unique(vapply(fits[failed], function(x)
           if (is.null(x)) "a parallel process returned no result" else conditionMessage(attr(x, "condition")),
           character(1))), collapse = "; "), call. = FALSE)
  fits
}

#-------------------------------------------------------------------------------
#' @title
#' One-Dimensional Log-Likelihood Function to be Optimized
#'
#' @description
#' Model log-likelihood function to be optimized only with respect to a parameter. To correctly identify this parameter inside the model
#' and inside the vector of all parameter, it is necessary to provide also the position (index) of this parameter in the vector.
#'
#' This function is internally used by the main function @AdPaikModel to perform, as said, the one-dimensional optimization
#' through 'optimize'.
#' It cannot be used to evaluate the log-likelihood function at a vector of parameter and at the provided data. For this purpose, we
#' have to use another implemented function, called @ll_AdPaik_eval.
#'
#' @details
#' This function firstly divides the individuals according to their group/cluster membership, extracting group customized dataset and
#' other variables, and then compute the group log-likelihood function through the function @ll_AdPaik_centre_1D.
#' The produced group log-likelihood value is summed together the
#' other values into a unique result, that corresponds to the overall (and final) log-likelihood value.
#'
#' @param x Value of the parameter, with respect to which the log-likelihood function has to be optimized.
#' @param index Index of the parameter inside the parameter vector.
#' For instance, if we need to optimize the log-likelihood function with respect to the first regressor,
#' then @x will be generic but @index will be equal to (n_intervals + 1) because in the parameter vector
#' the first regressor appears after the baseline log-hazard group (n_intervals elements).
#' @param params Parameter vector.
#' @param dataset Matrix containing only the formula regressors, that is the regressors appearing in the
#' formula object provided by the user and eventually modified if they are categorical (nd therefore transformed into dummy variables).
#' @param centre Individual membership to the clusters.
#' @param time_axis Temporal domain.
#' @param dropout_matrix Binary matrix indicating in which interval of the time domain an individual failed. For an individual,
#' the sum of the row elements must be equal to 1 (if he/she failed) or 0 (if he/she does not failed).
#' It has dimension equal to (n_individuals, n_intervals).
#' @param e_matrix Matrix of dimension (n_individual, n_intervals), where each element contains the evaluation of the temporal
#' integral, performed through the function @param time_int_eval.
#'
#' @return Overall log-likelihood function
#' 
#' @keywords internal

ll_AdPaik_1D <- function(x, index, params, dataset, centre,
                         time_axis, dropout_matrix, e_matrix){
  
  # Extract information from the input variables
  n_individuals <- dim(dataset)[1]
  n_regressors <- dim(dataset)[2]
  n_intervals <- length(time_axis) - 1
  n_params <- length(params)
  
  centre_codes <- levels(factor(centre))
  n_centres <- length(centre_codes)
  
  # Define a variable that contains the log-likelihood result
  # Then update it by summing the partial result of each centre (loglik_centre)
  ll_overall <- 0
  
  # Loop over each centre and compute the log-likelihood associated to it
  for (i in 1:n_centres){
    # Extract individuals in a centre
    indexes_centre <- which(centre == centre_codes[i])
    
    dataset_centre <- dataset[indexes_centre, , drop = FALSE]
    dropout_matrix_centre <- dropout_matrix[indexes_centre, , drop = FALSE]
    e_matrix_centre <- e_matrix[indexes_centre, , drop = FALSE]
    
    # Compute the log-likelihood of the centre
    ll_centre <- ll_AdPaik_centre_1D(x, index, params, dataset_centre,
                                     dropout_matrix_centre, e_matrix_centre)
    ll_overall <- ll_overall + ll_centre
  }
  return (ll_overall)
}#-------------------------------------------------------------------------------
#' @title
#' One-Dimensional Group log-Likelihood Function
#'
#' @description
#' This function simply implements the group log-likelihood function, following the definition.
#' It is internally used by @ll_AdPaik_1D and, therefore, it requires as first and second argument the parameter according to which the
#' global log-likelihood is one-dimensionally optimized and its position inside the vector of parameters.
#'
#' @param param_onedim One dimensional parameter, with respect to which the log-likelihood function
#' must be optmize.
#' @param index_param_onedim Index of the previous parameter inside the parameter vector.
#' @param params Parameter vector.
#' @param dataset Matrix of dataset regressors, with a number of rows equal to the number of individuals in a cluster.
#' @param dropout_matrix Binary matrix indicating in which interval of the time domain and individual failed. For an individual,
#' the sum of the row elements must be equal to 1 (if he/she failed) or 0 (if he/she does not failed).
#' It has dimension equal to (n_individuals, n_intervals)
#' @param e_matrix Matrix of dimension (n_individual, n_intervals), where each element contains the evaluation of the temporal
#' integral, performed through the function @param time_int_eval.
#'
#' @return Centre log-likelihood function.
#' 
#' @keywords internal


ll_AdPaik_centre_1D <- function(param_onedim, index_param_onedim, params, dataset,
                                dropout_matrix, e_matrix){

  params[index_param_onedim] <- param_onedim
  ll_AdPaik_centre_eval(params, dataset, dropout_matrix, e_matrix)
}

#-------------------------------------------------------------------------------
#' @title
#' Evaluation of Model log-Likelihood
#'
#' @description
#' Evaluation of the log-likelihood function at the provided parameter vector and data.
#'
#' @details
#' The function divides the individuals according to their group/cluster membership and then evaluates the group log-likelihood
#' through another implemented function, but using all and only the individuals belonging to that group.
#' Then the results are summed together to return the overall log-likelihood value.
#'
#' @param params Parameter vector
#' @param dataset Matrix of dimension equal to (number of individuals in the study, number of regressors), where only the regressors
#' indicated in the formula object are considered.
#' @param centre Vector of length equal to the number of individuals in the study, where each element corresponds to the individual
#' cluster membership.
#' @param time_axis Temporal domain
#' @param dropout_matrix Binary matrix indicating in which interval of the time domain and individual failed. For an individual,
#' the sum of the row elements must be equal to 1 (if he/she failed) or 0 (if he/she does not failed).
#' It has dimension equal to (n_individuals, n_intervals)
#' @param e_matrix Matrix of dimension (n_individual, n_intervals), where each element contains the evaluation of the temporal
#' integral, performed through the function @time_int_eval.
#'
#' @return Overall log-likelihood function value at the provided parameters and data
#'
#' @keywords internal

ll_AdPaik_eval <- function(params, dataset, centre, time_axis, dropout_matrix, e_matrix){
  
  # Extract information from input variables
  n_individuals <- dim(dataset)[1]
  n_regressors <- dim(dataset)[2]
  n_intervals <- length(time_axis) - 1
  n_params <- length(params)
  
  centre_codes <- levels(factor(centre))
  n_centres <- length(centre_codes)
  
  # Define a variable that contains the log-likelihood result
  # Then update it by summing the partial result of each centre (loglik_centre)
  ll_overall <- 0
  for (i in 1:n_centres){
    # Extract individuals in centre
    indexes_centre <- which(centre == centre_codes[i])
    dataset_centre <- dataset[indexes_centre, , drop = FALSE]
    e_matrix_centre <- e_matrix[indexes_centre, , drop = FALSE]
    dropout_matrix_centre <- dropout_matrix[indexes_centre, , drop = FALSE]
    
    # Compute the log-likelihood of the centre
    ll_centre <- ll_AdPaik_centre_eval(params, dataset_centre, dropout_matrix_centre, e_matrix_centre)
    ll_overall <- ll_overall + ll_centre
  }
  return (ll_overall)
}
#-------------------------------------------------------------------------------
#' @title
#' Evaluation of Model Group log-Likelihood
#'
#' @description
#' Evaluation of model group log-likelihood at the provided parameter vector and data.
#' This function is internally called by 'll_AdPaik_eval' to evaluate the log-likelihood function, considering
#' all and only the individuals belonging to a group.
#'
#' @param params Parameter vector.
#' @param dataset Matrix of dataset regressors, with a number of rows equal to the number of individuals in a cluster.
#' @param dropout_matrix Binary matrix indicating in which interval of the time domain and individual failed. For an individual,
#' the sum of the row elements must be equal to 1 (if he/she failed) or 0 (if he/she does not failed).
#' It has dimension equal to (n_individuals, n_intervals)
#' @param e_matrix Matrix of dimension (n_individual, n_intervals), where each element contains the evaluation of the temporal
#' integral, performed through the function @time_int_eval.
#'
#' @return Group log-likelihood evaluation
#'
#' @keywords internal

ll_AdPaik_centre_eval <- function(params, dataset, dropout_matrix, e_matrix){

  L <- ncol(dropout_matrix)
  R <- ncol(dataset)
  phi <- params[seq_len(L)]
  beta <- params[L + seq_len(R)]
  mu1 <- params[L + R + 1]
  nu <- params[L + R + 2]
  gamma <- params[L + R + 2 + seq_len(L)]
  if (any(!is.finite(params)) || mu1 <= 0 || mu1 >= 1 ||
      nu <= 0 || any(gamma <= 0)) return(-Inf)

  eta <- outer(as.numeric(dataset %*% beta), phi, "+")
  A <- colSums(e_matrix * exp(eta))
  if (any(!is.finite(A))) return(-Inf)
  allocation <- frailty_allocation(colSums(dropout_matrix), A, mu1, nu, gamma)
  sum(dropout_matrix * eta) -
    (mu1 / nu) * log1p(nu * sum(A)) -
    sum(((1 - mu1) / gamma) * log1p(gamma * A)) + allocation$log_sum
}

#-------------------------------------------------------------------------------
#' @title Inspect a One-Dimensional Log-Likelihood Slice
#'
#' @description
#' Maximizes the log-likelihood over one parameter while holding the others fixed,
#' and optionally plots the resulting slice.
#'
#' @details
#' With `flag_optimal_params = TRUE`, the other parameters are fixed at
#' `optimal_params`; use `n_iter = 1` because repeated calls examine the same slice.
#' Otherwise, each iteration draws a new vector uniformly within the supplied
#' bounds and fixes the other parameters at those values. Use `set.seed()` to
#' reproduce the random draws.
#'
#' These are likelihood slices, not profile likelihoods: the other parameters are
#' not reoptimized at each point. A slice can reveal local shape or suggest that
#' the fitted point needs further optimization, but it does not establish a global
#' maximum or a confidence interval. Its maximizer need not coincide with the
#' parameter returned by the multidimensional search.
#'
#' @inheritParams AdPaikModel
#' @param index_param_to_vary Position in the full parameter vector, ordered as
#' baseline log-hazards, regression coefficients, \eqn{\mu_1}, \eqn{\nu}, then
#' interval-specific \eqn{\gamma_k}. The block lengths are \eqn{(L,R,1,1,L)}.
#' @param flag_optimal_params Logical. Hold the other parameters at `optimal_params`
#' if `TRUE`; otherwise draw them within their bounds for each iteration.
#' @param optimal_params Parameter vector, typically `result$OptimalParameters`
#' from [AdPaikModel()]. Required when `flag_optimal_params = TRUE`; use `NULL` otherwise.
#' @param n_iter Number of slices to examine. Defaults to 5.
#' @param flag_plot Logical. Draw each slice if `TRUE`.
#' @param n_points Number of interior evaluation points for each plot.
#' @param cex,cex_max Point sizes for the slice and its selected maximum.
#' @param color_bg,color_max_bg Point fill colors for the slice and its selected maximum.
#' @param pch Plotting symbol.
#'
#' @return An `AdPaik_1D` object containing `EstimatedParameter` and
#' `OptimizedLoglikelihood`, numeric vectors of length `n_iter`.
#' Plots are produced as a side effect when `flag_plot = TRUE`.
#'
#' @seealso [AdPaikModel()]
#'
#' @importFrom stats terms runif optimize
#' @importFrom graphics lines points legend
#' 
#' @export
#'
#' @examples
#' # A small example: six degree courses and three time intervals, with a
#' # reduced search budget to keep it fast.
#' data(data_dropout)
#' data_small <- subset(data_dropout,
#'                      group %in% c("CosA", "CosB", "CosC", "CosD", "CosE", "CosF"))
#' formula <- time_to_event ~ Gender + CFUP + cluster(group)
#' time_axis <- c(1.0, 2.3, 4.3, 6.0)
#' eps <- 1e-10
#' categories_range_min <- c(-8, -2, eps, eps, eps)
#' categories_range_max <- c(-eps, 0.5, 1 - eps, 1, 10)
#' \donttest{
#' # Identify a parameter existence range: the first baseline log-hazard,
#' # with the other parameters drawn at random
#' analysis_1D <- AdPaik_1D(formula, data_small, time_axis,
#'                          index_param_to_vary = 1,
#'                          flag_optimal_params = FALSE, optimal_params = NULL,
#'                          flag_plot = TRUE,
#'                          categories_range_min, categories_range_max, n_iter = 5)
#'
#' # Or study the log-likelihood in nu (parameter 7 with three intervals and
#' # two regressors), with the other parameters at the fitted values
#' result <- AdPaikModel(formula, data_small, time_axis,
#'                       categories_range_min, categories_range_max, n_extrarun = 10)
#' analysis_1D <- AdPaik_1D(formula, data_small, time_axis,
#'                          index_param_to_vary = 7, flag_optimal_params = TRUE,
#'                          flag_plot = TRUE, optimal_params = result$OptimalParameters,
#'                          categories_range_min, categories_range_max, n_iter = 1)
#' }


AdPaik_1D <- function(formula, data, time_axis,
                      index_param_to_vary, flag_optimal_params = FALSE, 
                      optimal_params = NULL,
                      categories_range_min, categories_range_max,
                      n_iter = 5, tol_optimize = 1e-6,
                      flag_plot = FALSE, n_points = 150,
                      cex = 0.7, cex_max = 0.8, 
                      color_bg = "black", color_max_bg = "red",
                      pch = 21){
  
  # Check all input variables are provided
  if(missing(categories_range_max))
    stop("At least one input variable is missing, with no default.")
  
  # Check time_axis vector
  check.time_axis(time_axis)
  
  # Check elements of the dataset
  check.dataset(data)
  
  # Check variables of formula are contained in dataset
  check.formula_terms(formula, data)
  
  # Check either the optimal parameters are provided or they must be simulated
  check.flag_optimal_params(optimal_params, flag_optimal_params)
  
  # Extract elements of the formula object
  formula_variables <- all.vars(formula)
  
  # Extract position of cluster
  special <- c("cluster")
  terms_object <- terms(formula, specials = special, data = data)
  cluster_index <- attr(terms_object, "specials")$cluster
  parts <- formula_parts(formula, data)
  cluster_name <- parts$cluster
  
  # Extract response (time_to_event)
  response <- parts$response
  
  # Extract covariates
  covariates <- parts$covariates
  
  # Create variables of the right structure: time_to_event, centre, dataset
  time_to_event <- as.numeric(data[,response])
  n_individuals <- length(time_to_event)
  
  centre <- data[,cluster_name]
  centre_codes <- levels(factor(centre))
  n_centres <- length(centre_codes)
  
  # Use the same categorical contrasts for fitting, slices and prediction.
  dataset <- adpaik_design_matrix(data, covariates)
  new_covariates <- colnames(dataset)
  
  # Extract information about n_regressors (R), n_intervals (L), n_individuals,
  # n_groups (N), n_params (P), n_run
  n_individuals <- dim(dataset)[1]
  n_regressors <- dim(dataset)[2]
  n_intervals <- length(time_axis) - 1
  n_params <- 2 * n_intervals + n_regressors + 2
  
  # Check existence provided index
  check.index(index_param_to_vary, n_params)
  
  # Define vector of categories for Adapted Paik et al.'s Model
  params_categories <- c(n_intervals, n_regressors, 1, 1, n_intervals)
  n_categories <- length(params_categories)
  
  # Check the correctness of provided range categories
  check.categories_params(n_categories, categories_range_min, categories_range_max)
  
  # Generate extended vector of parameters ranges
  params_range_min <- params_range_max <- c()
  for(c in 1: n_categories){
    n_params_in_c <- params_categories[c]
    params_range_min <- c(params_range_min, 
                          rep(categories_range_min[c], n_params_in_c))
    params_range_max <- c(params_range_max, 
                          rep(categories_range_max[c], n_params_in_c))
  }
  
  # Check that provided optimal parameters are contained in their min, max range
  if(flag_optimal_params)
    check.range_params(optimal_params, params_range_min, params_range_max)
  
  # Build the matrices e_{ijk} and d_{ijk}
  e_matrix <- matrix(rep(0, n_intervals * n_individuals), 
                     n_individuals, n_intervals)
  dropout_matrix <- matrix(rep(0, n_intervals * n_individuals), 
                           n_individuals, n_intervals)
  for(j in 1:n_individuals){
    for(k in 1:n_intervals){
      e_matrix[j,k] <- time_int_eval(time_to_event[j], k, time_axis)
      
      if ((time_to_event[j] < time_axis[k+1]) & (time_to_event[j] >= time_axis[k])){
        dropout_matrix[j,k] <- 1
      }
    }
  }
  
  # Store the estimated optimal parameter value and the optimal log-likelihood value
  param_optimal <- rep(0, n_iter)
  ll_optimized <- rep(0, n_iter)
  
  # Perform one-dimensional optimizatino
  params <- rep(0, n_params)
  for(iter in 1:n_iter){
    # Generate initial parameters according to the flag
    if(! flag_optimal_params){
      for(p in 1:n_params)
        params[p] <- runif(1, params_range_min[p], params_range_max[p])
    }
    else{
      params <- optimal_params
      params[index_param_to_vary] <- runif(1, params_range_min[index_param_to_vary], 
                                           params_range_max[index_param_to_vary])
    }
    
    # Optimize the log-likelihood wrt the indicated parameter
    result_optimize <- suppressWarnings(
      optimize(ll_AdPaik_1D,
               c(params_range_min[index_param_to_vary], 
                 params_range_max[index_param_to_vary]),
               maximum = TRUE, tol = tol_optimize,
               index_param_to_vary, params, dataset, centre,
               time_axis, dropout_matrix, e_matrix)
    )
    
    param_optimal[iter] <- result_optimize$maximum
    ll_optimized[iter] <- result_optimize$objective
    
    if(flag_plot){
      param_1D <- param_optimal[iter]
      ll_1D <- ll_optimized[iter]
      plot_ll_1D(param_1D, index_param_to_vary, ll_1D, params,
                 params_range_min[index_param_to_vary], 
                 params_range_max[index_param_to_vary],
                 dataset, centre, time_axis, dropout_matrix, e_matrix,
                 n_points, cex, cex_max, color_bg, color_max_bg, pch)
    }
  }
  
  return_list <- list("EstimatedParameter" = param_optimal,
                      "OptimizedLoglikelihood" = ll_optimized)
  
  return (return_list)
}
