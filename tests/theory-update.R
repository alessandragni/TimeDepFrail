library(TimeDepFrail)
internal <- function(name) getFromNamespace(name, "TimeDepFrail")
allocation <- internal("frailty_allocation")
moments <- internal("frailty_allocation_moments")
ll <- internal("ll_AdPaik_centre_eval")
close <- function(x, y, tolerance = 1e-10) stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))

# Independent direct enumeration of W_j on small examples.
enumerate <- function(D, A, mu, nu, gamma) {
  grid <- as.matrix(expand.grid(lapply(D, function(d) 0:d)))
  total <- rowSums(grid)
  a <- mu / nu; b <- 1 / nu + sum(A)
  ak <- (1 - mu) / gamma; bk <- 1 / gamma + A
  weights <- gamma(a + total) / gamma(a) / b^total
  for (k in seq_along(D)) weights <- weights * choose(D[k], grid[, k]) *
    gamma(ak[k] + D[k] - grid[, k]) / gamma(ak[k]) / bk[k]^(D[k] - grid[, k])
  p <- weights / sum(weights)
  ma <- (a + total) / b
  va <- (a + total) / b^2
  me <- ve <- vz <- ce <- numeric(length(D))
  for (k in seq_along(D)) {
    e <- (ak[k] + D[k] - grid[, k]) / bk[k]
    v <- e / bk[k]
    me[k] <- sum(p * e)
    ve[k] <- sum(p * (v + e^2)) - me[k]^2
    vz[k] <- sum(p * (va + v + (ma + e)^2)) - sum(p * (ma + e))^2
    # Conditionally independent given the allocation: the covariance is the mixture one.
    ce[k] <- sum(p * ma * e) - sum(p * ma) * me[k]
  }
  list(log_sum = log(sum(weights)), moments = list(alpha = sum(p * ma), eps = me,
    alphaVar = sum(p * (va + ma^2)) - sum(p * ma)^2, epsVar = ve, ZVar = vz,
    alphaEpsCov = ce))
}

for (D in list(c(2, 1, 0), c(0, 0), 3, c(1, 1))) {
  A <- seq(.2, .8, length.out = length(D))
  g <- seq(.5, .9, length.out = length(D))
  mix <- allocation(D, A, .4, .7, g, TRUE)
  ref <- enumerate(D, A, .4, .7, g)
  close(mix$log_sum, ref$log_sum)
  close(moments(mix), ref$moments)
}
# No events/exposure recovers the prior without maximum normalization.
m <- moments(allocation(c(0, 0), c(0, 0), .4, .7, c(.5, .9), TRUE))
close(m$alpha, .4); close(m$eps, c(.6, .6)); close(m$ZVar, .4 * .7 + .6 * c(.5, .9))

# A direct numerical integral over the common frailty for one event per interval.
A <- c(.3, .8); mu <- .4; nu <- .7; g <- c(.5, .9)
a <- mu / nu; ak <- (1 - mu) / g; bk <- 1 / g + A
integral <- integrate(function(alpha) {
  dgamma(alpha, a, rate = 1 / nu) * exp(-alpha * sum(A)) *
    (1 + g[1] * A[1])^(-ak[1]) * (alpha + ak[1] / bk[1]) *
    (1 + g[2] * A[2])^(-ak[2]) * (alpha + ak[2] / bk[2])
}, 0, Inf, rel.tol = 1e-10)$value
params <- c(0, 0, 0, mu, nu, g)
x <- matrix(0, 2, 1); d <- diag(2); e <- rbind(A / 2, A / 2)
close(ll(params, x, d, e), log(integral))
close(internal("ll_AdPaik_centre_1D")(.4, 4, params, x, d, e), ll(params, x, d, e))
close(internal("ll_AdPaik_1D")(.4, 4, params, x, c("a", "b"), 0:2, d, e),
      internal("ll_AdPaik_eval")(params, x, c("a", "b"), 0:2, d, e))
# Single interval and single regressor retain matrix dimensions.
p1 <- c(0, 0, mu, nu, .5)
stopifnot(is.finite(internal("ll_AdPaik_eval")(p1, x, c("a", "b"), 0:1,
  matrix(c(1, 0), 2, 1), matrix(.5, 2, 1))))

# Event-interval exposure is retained and event counts match half-open intervals.
times <- c(.5, 1, 2, 2.1)
event <- internal("extract_event_data")(matrix(0, 4, 1), times, rep("a", 4), 0:2, c(0, 0), 0)
close(event$N_ik, matrix(c(1, 1), 1)); close(event$N_i, 2)
close(event$cum_hazard_group, matrix(c(3.5, 2), 1))
pf <- internal("post_frailty_internal")(params, matrix(0, 4, 1), times, rep("a", 4), 0:2)
ref <- enumerate(c(1, 1), c(3.5, 2), mu, nu, g)$moments
close(pf$PostFrailtyEst$alpha, ref$alpha); close(pf$PostFrailtyEst$eps, matrix(ref$eps, 1))
close(pf$PostFrailtyVar$ZVar, matrix(ref$ZVar, 1))

# Hundreds of events and small dispersions must not overflow Gamma functions.
for (scale in c(1, 1e-10)) {
  mix <- allocation(c(220, 180, 0), c(130, 160, 40), .4, .7 * scale, g[c(1, 2, 1)] * scale, TRUE)
  stopifnot(is.finite(mix$log_sum), all(is.finite(unlist(moments(mix)))))
  close(sum(mix$prob_total), 1, 1e-8)
}

# With no events the alpha posterior is exactly Gamma: check simulated quantiles.
pf0 <- internal("post_frailty_internal")(params, matrix(0, 2, 1), c(2.1, 2.1), c("a", "a"), 0:2)
set.seed(42)
ci <- internal("frailty_posterior_quantiles")(pf0$PostFrailtyEst, .95, "alpha", 100000L)
close(as.numeric(ci), qgamma(c(.025, .975), mu / nu, rate = 1 / nu + 4), .015)
obj <- list(PosteriorFrailtyEstimates = pf$PostFrailtyEst, NClusters = 1, NIntervals = 2, ClusterCodes = "a")
set.seed(5); ci <- post_frailty_confint(obj)
stopifnot(identical(dim(ci), c(2L, 2L)), all(ci >= 0), all(ci[, 1] < ci[, 2]))
set.seed(5); close(ci, post_frailty_confint(obj))
stopifnot(inherits(try(post_frailty_confint(obj, flag_eps = TRUE, flag_alpha = TRUE), silent = TRUE), "try-error"))
cat("Revised likelihood and posterior checks passed.\n")
