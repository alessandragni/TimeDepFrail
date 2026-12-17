#' @title
#' Compute the Conditional Survival Function
#'
#' @description
#' Computes the conditional survival function based on the 'Adapted Paik et al.' model's
#' given the estimated coefficients and frailty effects.
#'
#' @details
#' The survival function is evaluated as an explicit function of time, using the
#' partial exposure \eqn{e_k(t) = \max\{0, \min(t, a_k) - a_{k-1}\}} for the interval
#' containing each evaluation time. Only the elapsed part of the current interval
#' contributes to the cumulative hazard.
#'
#' @param result S3 object of class 'AdPaik' containing model results.
#' @param time_points Numerical vector of times at which the survival function is
#' evaluated. Defaults to the interval endpoints of the time domain. All times
#' must lie within the fitted time domain, including its boundaries; extrapolation
#' outside this domain is not supported.
#'
#' @return A dataset where each row corresponds to an individual unit in the dataset,
#' and the columns represent the survival function values at the requested times,
#' with the first column indicating the cluster to which the individual belongs.
#'
#' @export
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
#' survivalAdPaik(result)
#'  }  
survivalAdPaik <- function(result, time_points = result$TimeDomain[-1]) {
  # Check for valid input
  if (!inherits(result, "AdPaik")) stop("'result' must be of class 'AdPaik'.")
  
  data <- as.data.frame(result$dataset, optional = TRUE, stringsAsFactors = FALSE)
  beta <- coef.AdPaik(result)
  covariate_levels <- result$CovariateLevels
  if (is.null(covariate_levels)) {
    parts <- check.formula_terms(result$formula, data)
    covariate_levels <- adpaik_covariate_levels(data, parts$covariates)
  }
  design <- adpaik_design_matrix(data, covariate_levels)
  # Legacy fits may have duplicate labels. Their original column order is
  # retained when it matches exactly; character subscripting would repeat columns.
  if (!identical(names(beta), colnames(design))) {
    labels <- make.unique(colnames(design))
    if (length(beta) != length(labels) || anyDuplicated(names(beta)) ||
        !setequal(names(beta), labels))
      stop("Covariates do not match the fitted coefficients; refit the model.")
    design <- design[, match(names(beta), labels), drop = FALSE]
  }
  linear_predictor <- as.numeric(design %*% beta)

  if (!is.numeric(time_points) || length(time_points) == 0 || any(!is.finite(time_points)))
    stop("'time_points' must be a vector of finite times.")
  if (any(time_points < min(result$TimeDomain) | time_points > max(result$TimeDomain)))
    stop("'time_points' must lie within the fitted time domain; extrapolation is not supported.")

  group_variable <- data[[result$ClusterVariable]]
  group_index <- match(as.character(group_variable), as.character(result$ClusterCodes))
  intervals <- seq_len(result$NIntervals)
  phi <- result$OptimalParameters[intervals]
  log_group_hazard <- sweep(log(result$PosteriorFrailtyEstimates$Z), 2L, phi, "+")
  cum_hazard <- matrix(0, nrow(data), length(time_points))
  for (m in seq_along(time_points)) {
    exposure <- pmax(0, pmin(time_points[m], result$TimeDomain[-1L]) -
                       result$TimeDomain[intervals])
    active <- exposure > 0
    if (any(active)) {
      terms <- sweep(log_group_hazard[, active, drop = FALSE], 2L, log(exposure[active]), "+")
      log_cumulative <- apply(terms, 1L, frailty_log_sum)
      cum_hazard[, m] <- exp(linear_predictor + log_cumulative[group_index])
    }
  }

  survival = data.frame('group'=group_variable, 'survival'=exp(-cum_hazard))
  rownames(survival) = seq_len(nrow(survival))
  # Return survival function
  return(survival)
}


#-------------------------------------------------------------------------------
#' @title
#' Plot of Conditional Survival Function
#'
#' @description
#' Plots the conditional survival function based on the 'Adapted Paik et al.' model's
#' estimated coefficients and frailty effects, for each unit at the endpoints of the time intervals.
#'
#' @param result S3 object of class 'AdPaik' containing model results.
#' @param lwd The line width of the plot. Default is 1.
#' @param xlim A numeric vector specifying the range for the x-axis (intervals). Default is min-max value of the time domain.
#' @param ylim A numeric vector specifying the range for the y-axis (intervals). Default is the range 0-1.
#' @param xlab,ylab String giving the x and y axis name. Default values are 'Time' and 'Values'.
#' @param main Title of the plot. Default title is 'Survival'.
#' @param cex Dimension of the points used for plotting the estimates. Defaults to 0.2.
#' @param cexlegend Dimension of the text used for the legend. Defaults to 0.9.
#'
#' @return The plot of the conditional survival function.
#'
#' @export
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
#' plot_survivalAdPaik(result)
#'  } 
plot_survivalAdPaik <- function(result, lwd = 1, 
                          xlim = c(min(result$TimeDomain), max(result$TimeDomain)), ylim = c(0,1),
                          xlab = "Time", ylab = "Values", main = "Conditional Survival",
                          cex = 0.2, cexlegend = 0.8){
  
  # Evaluate and plot the curves at the same times, i.e. the interval endpoints
  time_points <- result$TimeDomain[-1]
  survival_df = survivalAdPaik(result, time_points)

  # Assuming the first column in survival_df contains the group variable
  group_variable <- survival_df[, 1]  # Extract the group variable
  group_data <- as.matrix(survival_df[, -1, drop = FALSE])
  
  # Order group levels using levels(factor())
  ordered_levels <- levels(factor(group_variable))  # Get ordered levels of the group variable
  # Fixed colors, without altering the user's random number stream
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    seed_state <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", seed_state, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(1)
  group_colors <-stats::setNames(sample(grDevices::colors(), length(ordered_levels)), ordered_levels)  # Assign colors to ordered levels
  
  plot(time_points, group_data[1, ], type = "n",
       main = main, xlab = xlab, ylab = ylab,
       xlim = xlim, ylim = ylim)
  for(i in seq_len(nrow(group_data))){
    color <- group_colors[as.character(group_variable[i])]
    points(time_points, group_data[i, ], cex = cex, col = color)
    lines(time_points, group_data[i, ], col = color, lwd = lwd)
  }
  
  # Add a horizontal legend outside the plot on the right, split into two rows
  legend(
    "bottomleft",  
    legend = names(group_colors),  # Ordered group labels
    col = group_colors, 
    lwd = lwd, 
    title = "Groups", 
    cex = cexlegend,
    ncol = 3      # Split the legend into columns
  )
}



