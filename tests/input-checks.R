library(TimeDepFrail)

# Small dataset with administrative censoring coded beyond the end of follow-up.
set.seed(3)
n <- 120
d <- data.frame(t = runif(n, 0, 5), x = rnorm(n), g = sample(c("a", "b", "c", "d"), n, TRUE))
d$t[d$t > 4] <- 4.1
eps <- 1e-10
rmin <- c(-8, -2, eps, eps, eps)
rmax <- c(-eps, 2, 1 - eps, 1, 10)
ta <- c(0, 2, 4)
fails_with <- function(expr, pattern) {
  msg <- tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
  if (!grepl(pattern, msg, fixed = TRUE))
    stop("Expected an error matching '", pattern, "', got: '", msg, "'")
}
fit <- function(formula, data) {
  set.seed(10)
  suppressWarnings(AdPaikModel(formula, data, ta, rmin, rmax, n_extrarun = 3))
}

# The position of cluster() in the formula, and of the columns in the data, is irrelevant.
reference <- fit(t ~ x + cluster(g), d)
stopifnot(identical(reference$Regressors, "x"), identical(reference$ClusterVariable, "g"))
for (other in list(fit(t ~ cluster(g) + x, d), fit(t ~ x + cluster(g), d[, c("g", "x", "t")])))
  stopifnot(isTRUE(all.equal(other$OptimalParameters, reference$OptimalParameters)),
            identical(other$Regressors, "x"), identical(other$ClusterVariable, "g"))

# Formula errors are reported before fitting.
fails_with(AdPaikModel(t ~ cluster(g), d, ta, rmin[-2], rmax[-2]), "At least one covariate")
fails_with(AdPaikModel(t ~ x, d, ta, rmin, rmax), "No 'cluster' variable")
fails_with(AdPaikModel(t ~ log(x) + cluster(g), d, ta, rmin, rmax), "'log(x)' not contained")
fails_with(AdPaikModel(t ~ x + cluster(g), d[d$g == "a", ], ta, rmin, rmax), "Only one cluster")

# Ranges violating the model constraints are rejected before fitting.
fails_with(AdPaikModel(t ~ x + cluster(g), d, ta, replace(rmin, 3, 0), rmax), "'mu1'")
fails_with(AdPaikModel(t ~ x + cluster(g), d, ta, rmin, replace(rmax, 3, 1)), "'mu1'")
fails_with(AdPaikModel(t ~ x + cluster(g), d, ta, replace(rmin, 4, 0), rmax), "'nu'")
fails_with(AdPaikModel(t ~ x + cluster(g), d, ta, replace(rmin, 5, 0), rmax), "'gamma'")
fails_with(AdPaik_1D(t ~ x + cluster(g), d, ta, 1, categories_range_min = replace(rmin, 5, 0),
                     categories_range_max = rmax), "'gamma'")

# Plotting the survival curves does not alter the user's random number stream.
grDevices::pdf(NULL)
set.seed(7); expected <- runif(1)
set.seed(7); plot_survivalAdPaik(reference); observed <- runif(1)
invisible(grDevices::dev.off())
stopifnot(identical(observed, expected))
cat("Input checks passed.\n")
