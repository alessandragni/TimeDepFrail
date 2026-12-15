library(TimeDepFrail)
internal <- function(name) getFromNamespace(name, "TimeDepFrail")
flip <- internal("AdPaik_boundary_flip")
ll_eval <- internal("ll_AdPaik_eval")
time_int <- internal("time_int_eval")

# Dropout data of the worked example, at the optimum reached without the boundary flip
# (gamma_1 at its upper bound 10). As gamma_1 -> 0 or -> Inf there is no heterogeneity in
# the first interval, up to a shift of phi_1, and the flip to the lower bound, with phi_1
# maximized jointly, increases the log-likelihood.
data(data_dropout)
time_axis <- c(1.0, 1.4, 1.8, 2.3, 3.1, 3.8, 4.3, 5.0, 5.5, 5.8, 6.0)
t <- as.numeric(data_dropout$time_to_event)
x <- cbind(as.numeric(data_dropout$Gender == "Male"), data_dropout$CFUP)
L <- length(time_axis) - 1
e <- d <- matrix(0, length(t), L)
for (i in seq_along(t)) for (k in 1:L) {
  e[i, k] <- time_int(t[i], k, time_axis)
  d[i, k] <- t[i] >= time_axis[k] & t[i] < time_axis[k + 1]
}
params <- c(-3.809107, -4.535563, -3.098457, -5.744404, -4.784498, -3.737330, -6.113810,
            -3.900992, -5.934400, -5.012287, 0.2265698, -1.271184, 0.7303482, 6.230580e-04,
            9.999999, 0.5242279, 0.1614177, 4.509547e-07, 0.2413238, 0.2515260, 0.1364079,
            1.153040, 4.509547e-07, 4.509547e-07)
eps <- 1e-10
range_min <- c(rep(-8, L), -2, -2, eps, eps, rep(eps, L))
range_max <- c(rep(-eps, L), 0.5, 0.5, 1 - eps, 1, rep(10, L))
group <- data_dropout$group
ll0 <- ll_eval(params, x, group, time_axis, d, e)
res <- flip(params, ll0, range_min, range_max, x, group, time_axis, d, e, 1e-8, 1e-6)
stopifnot("gamma_1" %in% res$Flipped, res$Params[15] < 1e-5,
          res$Loglikelihood > ll0 + 0.5,
          isTRUE(all.equal(res$Loglikelihood, ll_eval(res$Params, x, group, time_axis, d, e))),
          # only gamma_k and phi_k of the flipped intervals change
          all(res$Params[11:14] == params[11:14]))

# No parameter at a bound: nothing to flip.
inner <- params; inner[15 + c(0, 3, 8, 9)] <- 1
ll_inner <- ll_eval(inner, x, group, time_axis, d, e)
none <- flip(inner, ll_inner, range_min, range_max, x, group, time_axis, d, e, 1e-8, 1e-6)
stopifnot(none$NFlips == 0, identical(none$Params, inner), identical(none$Loglikelihood, ll_inner))

# The flips are recorded in the starts, and a flip never decreases the log-likelihood.
dat <- data.frame(t = c(.2, .7, 1.3, 2.1, .6, 1.2, 1.7, 2.1),
                  x = rep(c(0, 1), 4), g = rep(c("a", "b"), each = 4))
set.seed(17)
fit <- suppressWarnings(AdPaikModel(t ~ x + cluster(g), dat, 0:2,
  c(-3, -1, .1, .1, .1), c(0, 1, .9, 1, 1), n_extrarun = 0, tol_optimize = .01,
  print_previous_ll_values = c(FALSE, 3), n_starts = 3, n_cores = 1))
stopifnot("Flips" %in% names(fit$Starts), all(fit$Starts$Flips >= 0),
          fit$Loglikelihood == max(fit$Starts$Loglikelihood))

cat("Boundary flip tests passed.\n")
