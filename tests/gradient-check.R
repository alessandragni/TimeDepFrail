library(TimeDepFrail)
internal <- function(name) getFromNamespace(name, "TimeDepFrail")
close <- function(x, y, tolerance = 1e-6) stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))
gradient_check <- internal("gradient_check")

# Parameter layout for one interval and one regressor: (phi, beta, mu1, nu, gamma).
labels <- internal("params_labels")(1, "x")
stopifnot(identical(labels, c("phi_1", "x", "mu1", "nu", "gamma_1")))
lower <- c(-3, -1, .1, .1, .1)
upper <- c(0, 1, .9, 1, 1)
transform <- function(p) c(p[1:2], qlogis(p[3]), log(p[4:5]))
inverse <- function(q) c(q[1:2], plogis(q[3]), exp(q[4:5]))

# A quadratic in the original parameters has known gradient b - A (p - c).
A <- diag(c(2, 3, 5, 7, 11))
A[1, 2] <- A[2, 1] <- 1
centre <- c(-1, .5, .3, .6, .4)
b <- c(0, 0, 0, 0, 0)
loglik_p <- function(p) sum(b * p) - .5 * drop(crossprod(p - centre, A %*% (p - centre)))
score <- function(p) drop(b - A %*% (p - centre))
loglik_q <- function(q) loglik_p(inverse(q))
metadata <- function(p, covariance_q = diag(5), status = "ok")
  list(q = transform(p), mu_index = 3L, positive = 4:5,
       covariance_q = covariance_q, status = status)

# Interior point: the original-scale gradient matches the analytic score, the
# transformed one follows the chain rule, and nothing is at a bound.
p <- c(-1.5, .2, .5, .3, .7)
check <- gradient_check(loglik_q, p, lower, upper, metadata(p), labels)
stopifnot(inherits(check, "GradientCheck"), identical(names(check$Gradient), labels))
close(check$Gradient, score(p))
close(check$GradientTransformed, score(p) * c(1, 1, p[3] * (1 - p[3]), p[4], p[5]))
close(check$ProjectedGradient, score(p))
close(check$MaxAbsGradient, max(abs(score(p))))
close(check$NormGradient, sqrt(sum(score(p)^2)))
stopifnot(identical(check$WhichMax, labels[which.max(abs(score(p)))]),
          length(check$AtLowerBound) == 0, length(check$AtUpperBound) == 0)

# The relative distance uses the transformed-scale covariance.
covariance_q <- diag(c(.5, .2, 1, 2, 3))
check <- gradient_check(loglik_q, p, lower, upper, metadata(p, covariance_q), labels)
close(check$RelativeDistance,
      drop(crossprod(check$GradientTransformed, covariance_q %*% check$GradientTransformed)) / 5)
check <- gradient_check(loglik_q, p, lower, upper,
                        metadata(p, matrix(NA_real_, 5, 5), "not available"), labels)
stopifnot(is.na(check$RelativeDistance))

# At the unconstrained maximum the gradient vanishes.
check <- gradient_check(loglik_q, centre, lower, upper, metadata(centre), labels)
stopifnot(check$MaxAbsGradient < 1e-6)

# At a bound only a gradient component pointing back inside the range counts.
# Here every bound is violated: phi_1 is at its upper bound with a negative
# gradient, nu and gamma_1 at their lower bounds with positive gradients.
p <- c(0, .5, .3, .1, .1)
check <- gradient_check(loglik_q, p, lower, upper, metadata(p), labels)
g <- score(p)
stopifnot(g[1] < 0, g[4] > 0, g[5] > 0,
          identical(check$AtLowerBound, c("nu", "gamma_1")),
          identical(check$AtUpperBound, "phi_1"))
close(check$ProjectedGradient, g)
# Satisfied conditions: phi_1 at its upper bound with a positive gradient and
# gamma_1 at its lower bound with a negative gradient contribute nothing.
b <- c(10, 0, 0, 0, -10)
p <- c(0, .5, .3, .6, .1)
check <- gradient_check(loglik_q, p, lower, upper, metadata(p), labels)
g <- score(p)
stopifnot(g[1] > 0, g[5] < 0,
          identical(check$AtLowerBound, "gamma_1"), identical(check$AtUpperBound, "phi_1"))
close(check$ProjectedGradient, c(0, g[2:4], 0))
close(check$Gradient, g)

# End-to-end: a fit stores the check, and its gradient agrees with an
# independent central difference of the likelihood on the original scale.
set.seed(17)
dat <- data.frame(t = c(.2, .7, 1.3, 2.1, .6, 1.2, 1.7, 2.1),
                  x = rep(c(0, 1), 4), g = rep(c("a", "b"), each = 4))
fit <- suppressWarnings(AdPaikModel(t ~ x + cluster(g), dat, 0:2,
  c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0,
  tol_optimize = .01, print_previous_ll_values = c(FALSE, 3)))
check <- fit$GradientCheck
stopifnot(inherits(check, "GradientCheck"), length(check$Gradient) == fit$NParameters,
          all(is.finite(check$Gradient)), is.finite(check$MaxAbsGradient))
time_axis <- fit$TimeDomain
exposure <- sapply(1:2, function(k) pmax(0, pmin(dat$t, time_axis[k + 1]) - time_axis[k]))
events <- sapply(1:2, function(k) as.numeric(dat$t >= time_axis[k] & dat$t < time_axis[k + 1]))
loglik <- function(p) internal("ll_AdPaik_eval")(p, matrix(dat$x), dat$g, time_axis, events, exposure)
interior <- setdiff(names(check$Gradient), c(check$AtLowerBound, check$AtUpperBound))
stopifnot(length(interior) > 0)
p <- fit$OptimalParameters
for (name in interior) {
  i <- match(name, names(check$Gradient))
  h <- 1e-6 * max(1, abs(p[i]))
  plus <- minus <- p
  plus[i] <- p[i] + h
  minus[i] <- p[i] - h
  close((loglik(plus) - loglik(minus)) / (2 * h), check$Gradient[[i]], 1e-4)
}

# The check is reported by summary() and print(); older objects without it still print.
summary_lines <- capture.output(print(summary(fit)))
print_lines <- capture.output(print(fit))
stopifnot(any(grepl("Max |projected gradient|", summary_lines, fixed = TRUE)),
          any(grepl("Max |projected gradient|", print_lines, fixed = TRUE)),
          any(grepl("Parameters at a bound", summary_lines)))
old <- fit
old$GradientCheck <- NULL
stopifnot(any(grepl("not available (object fitted by an earlier version)",
                    capture.output(print(summary(old))), fixed = TRUE)),
          any(grepl("not available (object fitted by an earlier version)",
                    capture.output(print(old)), fixed = TRUE)))

# summary() names the parameters that conditional standard errors are fixed at.
conditional <- fit
conditional$ParameterInference$status <- "conditional on parameters at or near an optimization boundary (parameter indices: 6)"
conditional$ParameterInference$fixed <- 6L
stopifnot(identical(summary(conditional)$se_note,
                    "Standard errors are conditional on parameters fixed at their bounds: gamma_1."),
          any(grepl("fixed at their bounds: gamma_1", capture.output(print(summary(conditional))))))

cat("Gradient check tests passed.\n")
