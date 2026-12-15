library(TimeDepFrail)

dat <- data.frame(t = c(.2, .7, 1.3, 2.1, .6, 1.2, 1.7, 2.1),
                  x = rep(c(0, 1), 4), g = rep(c("a", "b"), each = 4))
fit_with_tolerance <- function(tolerance) {
  set.seed(17)
  suppressWarnings(AdPaikModel(t ~ x + cluster(g), dat, 0:2,
    c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0,
    tol_ll = tolerance, tol_optimize = 1e-6,
    print_previous_ll_values = c(FALSE, 3)))
}

# This real-data fixture has seven allowed sweeps. Its final likelihood changes
# are approximately 1.83e-6 and 5.00e-8, well separated from these tolerances.
exhausted <- fit_with_tolerance(1e-10)
last_run <- fit_with_tolerance(1e-6)
penultimate <- fit_with_tolerance(1e-5)
stopifnot(exhausted$NRun == 7, !exhausted$Status,
          last_run$NRun == 7, last_run$Status,
          penultimate$NRun == 6, penultimate$Status,
          identical(exhausted$OptimalParameters, last_run$OptimalParameters))

# A large tolerance must still permit optimization to start.
early <- fit_with_tolerance(1)
stopifnot(early$NRun == 2, early$Status, is.finite(early$Loglikelihood))
stopifnot(grepl("tolerance not reached", summary(exhausted)$convergence),
          grepl("tolerance reached", summary(last_run)$convergence))

stopifnot(formals(AdPaikModel)$n_extrarun == 150, formals(AdPaikModel)$tol_ll == 1e-8)

cat("Optimizer stopping-status checks passed.\n")
