#' Dropout Dataset
#'
#' This dataset is extracted from an administrative database provided by a 
#' non-specified university and tracks students enrolled in 2012 over three academic years (or 6 semesters).
#' We are interested in understanding what factors lead to students dropping out. 
#' Dropout students with a time-instant in the first semester have been removed, 
#' for internal reasons (the university cannot take preventive action to reduce or avoid their withdrawal).

#' The students are followed for at most 3 academic years or, equivalently, 
#' 6 semesters (follow-up periods), from the first day of lecture up to the time-instant 
#' of withdrawal (i.e. survival event) or the end of the academic year.
#'
#' @format A data frame with 4448 rows and 4 columns:
#' \describe{
#'   \item{Gender}{Categorical covariate (Male or Female).}
#'   \item{CFUP}{Standardized numerical covariate indicating the number of credits passed by the students by the end of the first semester.}
#'   \item{time_to_event}{Event time in semesters, or 6.1 for administrative censoring at 6. With a time axis ending at 6, values equal to 6 are also treated as censored because the final interval excludes its right endpoint.}
#'   \item{group}{Categorical variable indicating the student's course of study, with 16 different levels from CosA, CosB, ... , CosP.}
#' }
#' @seealso [AdPaikModel()] for event and censoring conventions.
#' @source Data for demonstration purposes.
"data_dropout"
