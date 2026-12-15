library(TimeDepFrail)
internal <- function(name) getFromNamespace(name, "TimeDepFrail")
close <- function(x, y, tolerance = 1e-7) stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))
information <- internal("frailty_information")

# Correlated quadratic: the full inverse differs from reciprocal diagonals.
precision <- matrix(c(4, 1.2, 1.2, 2), 2)
quad <- function(q) -as.numeric(crossprod(q, precision %*% q)) / 2
info <- information(quad, c(0, 0), c(.001, .002))
stopifnot(info$status == "ok")
close(info$covariance, solve(precision))
stopifnot(any(abs(diag(info$covariance) - 1 / diag(precision)) > .01))
for (fn in list(function(q) q[1]^2 - q[2]^2,
                function(q) -q[1]^2,
                function(q) -q[1]^2 - 1e-12 * q[2]^2,
                function(q) -Inf)) {
  bad <- information(fn, c(0, 0), c(.001, .001))
  stopifnot(bad$status != "ok", all(is.na(bad$covariance)))
}

# Test transformation/delta method against a known quadratic in q-space.
# Substitute only the likelihood in a local environment, leaving the package untouched.
se_fn <- internal("params_se")
env <- new.env(parent = environment(se_fn))
environment(se_fn) <- env
p <- c(-1, .2, .4, .7, .9) # one interval and one covariate
q0 <- c(p[1:2], qlogis(p[3]), log(p[4:5]))
precision5 <- diag(5) + matrix(.2, 5, 5)
env$ll_AdPaik_eval <- function(p, ...) {
  stopifnot(p[3] > 0, p[3] < 1, all(p[4:5] > 0))
  delta <- c(p[1:2], qlogis(p[3]), log(p[4:5])) - q0
  -as.numeric(crossprod(delta, precision5 %*% delta)) / 2
}
lo <- c(-3, -2, 1e-10, 1e-10, 1e-10)
hi <- c(3, 2, 1 - 1e-10, 3, 3)
args <- list(p, lo, hi, matrix(0, 2, 1), c("a", "a"), 0:1,
             matrix(0, 2, 1), matrix(1, 2, 1), .001)
se <- do.call(se_fn, args)
meta <- attr(se, "inference")
jac <- c(1, 1, p[3] * (1 - p[3]), p[4:5])
expected <- solve(precision5) * outer(jac, jac)
close(meta$covariance, expected); close(as.numeric(se), sqrt(diag(expected)))
ci <- internal("params_CI")(p, as.numeric(se), .95, meta)
z <- qnorm(.975); sdq <- sqrt(diag(solve(precision5)))
close(ci$ParamsCI_left, c(p[1:2] - z * sdq[1:2],
  plogis(q0[3] - z * sdq[3]), exp(q0[4:5] - z * sdq[4:5])))
stopifnot(ci$ParamsCI_left[3] > 0, ci$ParamsCI_right[3] < 1,
          all(ci$ParamsCI_left[4:5] > 0))

# A parameter at a bound is held fixed: the others get the covariance of the
# information without that coordinate, with one warning and no NaN sqrt warnings.
collect <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}
bound_args <- args
bound_args[[2]][1] <- p[1]
bound <- collect(do.call(se_fn, bound_args))
meta <- attr(bound$value, "inference")
stopifnot(length(bound$warnings) == 1, grepl("conditional on", bound$warnings),
          grepl("parameter indices: 1)", bound$warnings, fixed = TRUE),
          startsWith(meta$status, "conditional on"), identical(meta$fixed, 1L),
          is.na(bound$value[1]), all(is.finite(bound$value[-1])),
          all(is.na(meta$covariance[1, ])), all(is.na(meta$covariance[, 1])))
expected_free <- solve(precision5[-1, -1]) * outer(jac[-1], jac[-1])
close(meta$covariance[-1, -1], expected_free)
close(as.numeric(bound$value[-1]), sqrt(diag(expected_free)))
ci <- internal("params_CI")(p, as.numeric(bound$value), .95, meta)
stopifnot(is.na(ci$ParamsCI_left[1]), all(is.finite(ci$ParamsCI_left[-1])))

# Upper bounds of constrained parameters are handled in the same way.
bound_args <- args
bound_args[[3]][5] <- p[5]
bound <- collect(do.call(se_fn, bound_args))
stopifnot(length(bound$warnings) == 1, identical(attr(bound$value, "inference")$fixed, 5L),
          is.na(bound$value[5]), all(is.finite(bound$value[-5])))
close(attr(bound$value, "inference")$covariance[-5, -5],
      solve(precision5[-5, -5]) * outer(jac[-5], jac[-5]))

# If every parameter is at a bound, nothing can be estimated.
bound_args <- args
bound_args[[2]] <- p
bound <- collect(do.call(se_fn, bound_args))
stopifnot(length(bound$warnings) == 1, grepl("unavailable", bound$warnings),
          grepl("all estimates", bound$warnings), all(is.na(bound$value)))

# If the information of the free parameters is not positive definite, all are NA.
env$ll_AdPaik_eval <- function(p, ...) {
  delta <- c(p[1:2], qlogis(p[3]), log(p[4:5])) - q0
  -delta[1]^2
}
bound_args <- args
bound_args[[2]][1] <- p[1]
bound <- collect(do.call(se_fn, bound_args))
stopifnot(length(bound$warnings) == 1, grepl("unavailable", bound$warnings),
          grepl("after fixing", bound$warnings), all(is.na(bound$value)))

# End-to-end regression for the small dataset that formerly emitted sqrt warnings.
set.seed(17)
dat <- data.frame(t = c(.2, .7, 1.3, 2.1, .6, 1.2, 1.7, 2.1),
                  x = rep(c(0, 1), 4), g = rep(c("a", "b"), each = 4))
warnings <- character()
fit <- withCallingHandlers(AdPaikModel(t ~ x + cluster(g), dat, 0:2,
  c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0,
  tol_optimize = .01, print_previous_ll_values = c(FALSE, 3)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
stopifnot(length(warnings) == 1, grepl("observed information", warnings),
          !any(grepl("NaNs produced", warnings)),
          all(is.na(fit$StandardErrorParameters)),
          all(is.na(fit$ParametersCI$ParamsCI_left)),
          is.finite(fit$Loglikelihood),
          all(is.finite(post_frailty_est(fit))))
# Existing extractors must accept the added metadata and unavailable SEs.
coefseAdPaik(fit)
confint(fit)
cat("Parameter inference checks passed.\n")
