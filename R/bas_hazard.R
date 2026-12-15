#' @title
#' Baseline Hazard Step-Function
#'
#' @description
#' The method computes the baseline hazard step-function in each interval of the time-domain, using the estimated parameters
#' \eqn{\phi_k, \forall k}. By default it returns \eqn{\exp(\hat\phi_k)}.
#'
#' @details
#' With \code{normalize = TRUE}, the values are divided by their integral over
#' the fitted time domain, giving a shape with unit area rather than the fitted
#' hazard level. Values are computed from the fitted parameters, including for
#' older objects whose stored BaselineHazard component was normalized.
#'
#' For a fit produced by this version, \code{bas_hazard(object)} equals the
#' object's BaselineHazard component. When the stored component disagrees with
#' the fitted parameters, as in objects saved before baseline hazards retained
#' their fitted scale, the recomputed values are returned and a warning reports
#' the stale component.
#'
#' @param object S3 object of class 'AdPaik' returned by the main model output, that contains all the information for the computation
#' of the frailty standard deviation.
#' @param normalize Logical. Return a shape with unit integral over the fitted
#' time domain instead of the fitted baseline hazard. Defaults to FALSE.
#'
#' @return Numerical vector of length equal to the number of intervals of the time-domain, with the value of the baseline hazard step-function.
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
#' bas_hazard(result)
#' bas_hazard(result, normalize = TRUE)
#' }
bas_hazard <- function(object, normalize = FALSE){
  if (!is.logical(normalize) || length(normalize) != 1L || is.na(normalize))
    stop("'normalize' must be TRUE or FALSE.")

  # Reconstruct the hazard so older objects with normalized stored values work.
  baseline_hazard <- bas_hazard_internal(object$OptimalParameters, object$TimeDomain)

  # A stored component that disagrees with the fitted parameters is stale, so
  # report it rather than let the two scales be read interchangeably.
  stored <- object$BaselineHazard
  if (!is.null(stored) && !isTRUE(all.equal(as.numeric(stored), baseline_hazard)))
    warning("The 'BaselineHazard' component disagrees with the fitted parameters and is ignored; ",
            "it comes from a fit predating unnormalized baseline hazards. ",
            "Use bas_hazard() or refit the model.", call. = FALSE)

  if (normalize) {
    area <- sum(diff(object$TimeDomain) * baseline_hazard)
    if (!is.finite(area) || area <= 0)
      stop("Cannot normalize a baseline hazard with a non-positive or non-finite integral.")
    baseline_hazard <- baseline_hazard / area
  }
  baseline_hazard
}

#_______________________________________________________________________________________________________________________

#' @title
#' Internal Function for the Baseline Hazard Step-Function
#'
#' @description
#' The method computes the baseline hazard step-function in each interval of the time-domain, using the estimated parameters
#' \eqn{\phi_k, \forall k}, returning \eqn{\exp(\hat\phi_k)} without normalization.
#'
#'
#' @param optimal_params Numerical vector of length equal to the number of model parameters, containing the optimal estimated parameters.
#' @param time_axis Numerical vector of temporal domain.
#'
#' @return Numerical vector of length equal to the number of intervals of the time-domain, with the value of the baseline hazard step-function.
#'
#' @keywords internal
#' 
bas_hazard_internal <- function(optimal_params, time_axis){
  exp(optimal_params[seq_len(length(time_axis) - 1L)])
}
