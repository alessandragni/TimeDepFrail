library(TimeDepFrail)
internal <- function(name) getFromNamespace(name, "TimeDepFrail")
close <- function(x, y, tolerance = 1e-10) stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))

set.seed(17)
dat <- data.frame(t = c(.2, .7, 1.3, 2.1, .6, 1.2, 1.7, 2.1),
                  x = rep(c(0, 1), 4), g = rep(c("a", "b"), each = 4))
fit <- suppressWarnings(AdPaikModel(t ~ x + cluster(g), dat, 0:2,
  c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0,
  tol_optimize = .01, print_previous_ll_values = c(FALSE, 3)))

# Direct evaluation of the plug-in conditional survival function at a given time.
reference <- function(fit, time) {
  L <- fit$NIntervals
  exposure <- vapply(seq_len(L), function(k)
    internal("time_int_eval")(time, k, fit$TimeDomain), numeric(1))
  beta <- fit$OptimalParameters[L + seq_len(fit$NRegressors)]
  phi <- fit$OptimalParameters[seq_len(L)]
  group <- match(as.character(dat$g), as.character(fit$ClusterCodes))
  Z <- fit$PosteriorFrailtyEstimates$Z[group, , drop = FALSE]
  exp(-exp(dat$x * beta) * as.numeric(Z %*% (exp(phi) * exposure)))
}

# Default columns are the interval endpoints, where the exposure is the full width.
surv <- survivalAdPaik(fit)
stopifnot(ncol(surv) == fit$NIntervals + 1L, nrow(surv) == nrow(dat))
for (k in seq_len(fit$NIntervals))
  close(surv[, k + 1L], reference(fit, fit$TimeDomain[k + 1L]))

# Inside an interval only the elapsed part contributes, so the curve is an explicit
# function of time and is strictly above the value at the interval endpoint.
inside <- c(0.3, 0.5, 1.4, 1.9)
partial <- survivalAdPaik(fit, inside)
for (m in seq_along(inside)) close(partial[, m + 1L], reference(fit, inside[m]))
stopifnot(all(partial[, 2] > surv[, 2]), all(partial[, 4] > surv[, 3]))

# The left boundary has no accumulated exposure; curves decrease over the domain.
grid <- seq(min(fit$TimeDomain), max(fit$TimeDomain), length.out = 40)
curves <- as.matrix(survivalAdPaik(fit, grid)[, -1])
stopifnot(all(curves > 0), all(curves <= 1),
          all(apply(curves, 1, function(r) all(diff(r) <= 1e-12))))
close(as.numeric(survivalAdPaik(fit, min(fit$TimeDomain))[, 2]), rep(1, nrow(dat)))

# Unsupported extrapolation must not silently imply zero hazard after follow-up.
for (times in list(-.1, 2.1, c(1, 2.1))) {
  message <- tryCatch({survivalAdPaik(fit, times); ""}, error = conditionMessage)
  stopifnot(grepl("within the fitted time domain", message))
}

# Posterior covariance and posterior intervals are part of the model output.
cov_ae <- fit$PosteriorFrailtyVariance$alphaEpsCov
stopifnot(is.matrix(cov_ae), dim(cov_ae) == c(fit$NClusters, fit$NIntervals))
close(fit$PosteriorFrailtyVariance$ZVar,
      fit$PosteriorFrailtyVariance$alphaVar + fit$PosteriorFrailtyVariance$epsVar +
        2 * cov_ae)
ci <- fit$PosteriorFrailtyCI
stopifnot(inherits(ci, "PFCI.AdPaik"),
          dim(ci$PostFrailtyCI_left) == c(fit$NClusters, fit$NIntervals),
          all(ci$PostFrailtyCI_left > 0),
          all(ci$PostFrailtyCI_left < ci$PostFrailtyCI_right))

# Older saved objects omit covariance and inference metadata. Their ordinary
# extractors should work, while revised posterior intervals require refitting.
old <- fit
old$PosteriorFrailtyVariance$alphaEpsCov <- NULL
old$ParameterInference <- NULL
old$PosteriorFrailtyCI <- NULL
attr(old$PosteriorFrailtyEstimates, "allocation_data") <- NULL
old$StandardErrorParameters <- rep(.1, old$NParameters)
close(coef(old), coef(fit))
stopifnot(inherits(summary(old), "summary.AdPaik"))
close(confint(old), matrix(coef(old) + c(-1, 1) * qnorm(.975) * .1, 1))
close(survivalAdPaik(old)[, -1], surv[, -1])

# A new fit stores exactly what the extractor returns, so the component and
# bas_hazard() cannot disagree; the call must also be warning-free.
close(fit$BaselineHazard, exp(fit$OptimalParameters[seq_len(fit$NIntervals)]))
stale <- character()
quiet <- function(expr) withCallingHandlers(expr,
  warning = function(w) {stale <<- c(stale, conditionMessage(w)); invokeRestart("muffleWarning")})
close(quiet(bas_hazard(fit)), fit$BaselineHazard)
stopifnot(length(stale) == 0)

# Legacy normalized storage is ignored in favour of the fitted parameters, and
# the disagreement is reported rather than left for the caller to discover.
old$BaselineHazard <- bas_hazard(fit, normalize = TRUE)
close(quiet(bas_hazard(old)), bas_hazard(fit))
close(quiet(bas_hazard(old, normalize = TRUE)), old$BaselineHazard)
stopifnot(length(stale) == 2, all(grepl("disagrees with the fitted parameters", stale)))

# Normalization must weight by interval widths, not by a plain sum.
known_hazard <- fit
known_hazard$TimeDomain <- c(0, 1, 4)
known_hazard$OptimalParameters[1:2] <- log(c(.2, .6))
known_hazard$BaselineHazard <- c(.2, .6)
stale <- character()
close(quiet(bas_hazard(known_hazard)), c(.2, .6))
close(quiet(bas_hazard(known_hazard, normalize = TRUE)), c(.1, .3))
close(sum(diff(known_hazard$TimeDomain) * quiet(bas_hazard(known_hazard, TRUE))), 1)
stopifnot(length(stale) == 0)
for (invalid in list(NA, 1, "TRUE", c(TRUE, FALSE), logical())) {
  stopifnot(inherits(try(bas_hazard(fit, normalize = invalid), silent = TRUE), "try-error"))
}
message <- tryCatch({post_frailty_confint(old); ""}, error = conditionMessage)
stopifnot(grepl("Refit the model", message))

# Compatibility must not bypass validation when the optional covariance exists.
bad <- fit
bad$PosteriorFrailtyVariance$alphaEpsCov <- matrix(0, 1, 1)
stopifnot(inherits(try(coef(bad), silent = TRUE), "try-error"))
bad <- fit
names(bad$PosteriorFrailtyVariance)[4] <- "unexpected"
stopifnot(inherits(try(coef(bad), silent = TRUE), "try-error"))

# Exercise plotting with one interval and with just one observation. A temporary
# graphics device keeps tests noninteractive and leaves no plot in the source tree.
set.seed(17)
one_interval <- suppressWarnings(AdPaikModel(t ~ x + cluster(g), dat, 0:1,
  c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0,
  tol_optimize = .01, print_previous_ll_values = c(FALSE, 3)))
one_observation <- one_interval
one_observation$dataset <- one_observation$dataset[1, , drop = FALSE]
one_observation$NObservations <- 1
stopifnot(ncol(survivalAdPaik(one_interval)) == 2L,
          nrow(survivalAdPaik(one_observation)) == 1L)
local({
  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit({grDevices::dev.off(); unlink(plot_file)})
  plot_survivalAdPaik(fit)
  plot_survivalAdPaik(one_interval)
  plot_survivalAdPaik(one_observation)
  close(plot_bas_hazard(known_hazard), c(.2, .6))
  default_axis <- graphics::par("usr")[3:4]
  close(plot_bas_hazard(known_hazard, normalize = TRUE), c(.1, .3))
  close(graphics::par("usr")[3:4], default_axis / 2)
  close(quiet(plot_bas_hazard(old)), bas_hazard(fit))
  close(plot_bas_hazard(one_interval, normalize = TRUE), 1)
})

cat("Survival and model output checks passed.\n")
