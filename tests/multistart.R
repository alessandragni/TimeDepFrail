library(TimeDepFrail)
internal <- function(name) getFromNamespace(name, "TimeDepFrail")

dat <- data.frame(t = c(.2, .7, 1.3, 2.1, .6, 1.2, 1.7, 2.1),
                  x = rep(c(0, 1), 4), g = rep(c("a", "b"), each = 4))
fit_starts <- function(seed, ...) {
  set.seed(seed)
  suppressWarnings(AdPaikModel(t ~ x + cluster(g), dat, 0:2,
    c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0,
    tol_optimize = .01, print_previous_ll_values = c(FALSE, 3), ...))
}

# A single start is the default and records one random start.
single <- fit_starts(17)
stopifnot(identical(formals(AdPaikModel)$n_starts, 1), identical(formals(AdPaikModel)$n_cores, 1),
          nrow(single$Starts) == 1, single$Starts$Type == "random", single$Starts$Best,
          identical(single$Starts$Loglikelihood, single$Loglikelihood))

# Several starts: the first is the single-start fit, the returned fit is the best
# start, and the others redraw only the frailty parameters of the best fit so far.
multi <- fit_starts(17, n_starts = 5, n_cores = 2)
starts <- multi$Starts
stopifnot(nrow(starts) == 5, identical(starts$Start, 1:5),
          identical(starts$Round, c(0L, 1L, 1L, 2L, 2L)),
          identical(starts$Type, c("random", rep("frailty redraw", 4))),
          identical(starts$Loglikelihood[1], single$Loglikelihood),
          sum(starts$Best) == 1, starts$Loglikelihood[starts$Best] == max(starts$Loglikelihood),
          multi$Loglikelihood == max(starts$Loglikelihood),
          multi$Loglikelihood >= single$Loglikelihood,
          multi$NRun == starts$NRun[starts$Best], multi$Status == starts$Status[starts$Best],
          all(is.finite(multi$GradientCheck$Gradient)))

# Reproducible after set.seed(), and independent of how a round is executed.
again <- fit_starts(17, n_starts = 5, n_cores = 2)
stopifnot(identical(again$Starts, starts), identical(again$OptimalParameters, multi$OptimalParameters))
run_starts <- internal("run_starts")
draw <- function(k) { set.seed(k); runif(3) }
set.seed(99); forked <- run_starts(1:4, draw, 2); after_forked <- runif(1)
set.seed(99); serial <- run_starts(1:4, draw, 1); after_serial <- runif(1)
set.seed(99); untouched <- runif(1)
stopifnot(identical(forked, serial), identical(after_forked, untouched), identical(after_serial, untouched))

# A failing start is reported rather than silently dropped.
for (cores in 1:2) {
  failure <- tryCatch(run_starts(1:2, function(k) if (k == 2) stop("boom") else list(k), cores),
                      error = conditionMessage)
  stopifnot(grepl("boom", failure))
}

# Invalid arguments are rejected.
for (bad in list(0, 1.5, NA, c(2, 3)))
  stopifnot(inherits(try(fit_starts(1, n_starts = bad), silent = TRUE), "try-error"),
            inherits(try(fit_starts(1, n_cores = bad), silent = TRUE), "try-error"))

# summary() reports the starts only when there is more than one.
stopifnot(is.null(summary(single)$starts),
          grepl("^5 starts: [0-9]+ reached the best log-likelihood", summary(multi)$starts),
          any(grepl("Multi-start: 5 starts", capture.output(print(summary(multi))))))

cat("Multi-start tests passed.\n")
