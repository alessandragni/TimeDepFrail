# Exact allocation sums from the revised likelihood and posterior formulas.
frailty_log_sum <- function(x) {
  top <- max(x)
  if (!is.finite(top)) return(top)
  top + log(sum(exp(x - top)))
}

frailty_log_convolve <- function(x, y) {
  # Each coefficient is accumulated by log-sum-exp, without exponentiating
  # unscaled Gamma ratios or polynomial coefficients.
  out <- rep(-Inf, length(x) + length(y) - 1L)
  for (i in seq_along(y)) {
    at <- i - 1L + seq_along(x)
    old <- out[at]
    term <- x + y[i]
    top <- pmax(old, term)
    ok <- is.finite(top)
    out[at[ok]] <- top[ok] + log(exp(old[ok] - top[ok]) +
                                  exp(term[ok] - top[ok]))
  }
  out
}

frailty_allocation <- function(D, A, mu1, nu, gamma, posterior = FALSE) {
  L <- length(D)
  shape0 <- mu1 / nu
  shape <- (1 - mu1) / gamma
  rate0 <- 1 / nu + sum(A)
  rate <- 1 / gamma + A
  # Integer Gamma ratios via rising factorials avoid cancellation for large shapes.
  log_rising <- function(a, n) c(0, cumsum(log(a + (seq_len(n) - 1))))
  q <- lapply(seq_len(L), function(k) {
    r <- 0:D[k]
    lchoose(D[k], r) + log_rising(shape[k], D[k])[D[k] - r + 1] -
      (D[k] - r) * log(rate[k])
  })
  prefix <- vector("list", L + 1L)
  prefix[[1]] <- 0
  for (k in seq_len(L)) prefix[[k + 1L]] <- frailty_log_convolve(prefix[[k]], q[[k]])
  m <- 0:sum(D)
  common <- log_rising(shape0, sum(D)) - m * log(rate0)
  log_sum <- frailty_log_sum(common + prefix[[L + 1L]])
  ans <- list(log_sum = log_sum)
  if (!posterior) return(ans)
  suffix <- vector("list", L + 1L)
  suffix[[L + 1L]] <- 0
  for (k in rev(seq_len(L))) suffix[[k]] <- frailty_log_convolve(q[[k]], suffix[[k + 1L]])
  ans$prob_total <- exp(common + prefix[[L + 1L]] - log_sum)
  ans$pairs <- lapply(seq_len(L), function(k) {
    rest <- frailty_log_convolve(prefix[[k]], suffix[[k + 1L]])
    r <- rep(0:D[k], each = length(rest))
    total <- r + rep(seq_along(rest) - 1L, times = D[k] + 1L)
    log_prob <- common[total + 1L] + q[[k]][r + 1L] +
      rep(rest, times = D[k] + 1L)
    list(total = total, r = r, prob = exp(log_prob - frailty_log_sum(log_prob)))
  })
  ans$shape0 <- shape0
  ans$shape <- shape
  ans$rate0 <- rate0
  ans$rate <- rate
  ans$D <- D
  ans
}

frailty_allocation_moments <- function(mix) {
  m <- seq_along(mix$prob_total) - 1L
  p <- mix$prob_total / sum(mix$prob_total)
  mean_m <- sum(p * m)
  var_m <- sum(p * (m - mean_m)^2)
  alpha <- (mix$shape0 + mean_m) / mix$rate0
  alpha_var <- (mix$shape0 + mean_m + var_m) / mix$rate0^2
  eps <- eps_var <- z_var <- eps_cov <- numeric(length(mix$D))
  for (k in seq_along(eps)) {
    pair <- mix$pairs[[k]]
    mean_r <- sum(pair$prob * pair$r)
    var_r <- sum(pair$prob * (pair$r - mean_r)^2)
    covariance <- sum(pair$prob * (pair$total - mean_m) * (pair$r - mean_r))
    eps[k] <- (mix$shape[k] + mix$D[k] - mean_r) / mix$rate[k]
    eps_var[k] <- (mix$shape[k] + mix$D[k] - mean_r + var_r) / mix$rate[k]^2
    # Cov(alpha, eps | D) is generated entirely by the allocation mixture.
    eps_cov[k] <- -covariance / (mix$rate0 * mix$rate[k])
    z_var[k] <- alpha_var + eps_var[k] + 2 * eps_cov[k]
  }
  list(alpha = alpha, eps = eps, alphaVar = alpha_var,
       epsVar = eps_var, ZVar = pmax(0, z_var), alphaEpsCov = eps_cov)
}
