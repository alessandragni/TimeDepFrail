# Inspect a One-Dimensional Log-Likelihood Slice

Maximizes the log-likelihood over one parameter while holding the others
fixed, and optionally plots the resulting slice.

## Usage

``` r
AdPaik_1D(
  formula,
  data,
  time_axis,
  index_param_to_vary,
  flag_optimal_params = FALSE,
  optimal_params = NULL,
  categories_range_min,
  categories_range_max,
  n_iter = 5,
  tol_optimize = 1e-06,
  flag_plot = FALSE,
  n_points = 150,
  cex = 0.7,
  cex_max = 0.8,
  color_bg = "black",
  color_max_bg = "red",
  pch = 21
)
```

## Arguments

- formula:

  An additive formula such as `time ~ x1 + x2 + cluster(group)`. Use
  column names for the response and covariates, with one `cluster()`
  term, anywhere on the right-hand side, and at least one covariate.
  Interactions, inline transformations, and `Surv()` responses are not
  supported. The numeric response encodes events and administrative
  censoring as described in the Observation times and censoring section
  of
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- data:

  A data frame, or a matrix with named columns, containing the formula
  variables. Model columns must contain complete observations. Supply
  finite numeric times at or after the first cut-point and finite values
  for numeric covariates. Numeric strings are accepted as times, as in
  `data_dropout`. Factor responses must be converted explicitly. Cluster
  labels may be factors. Characters use the first alphabetical level as
  reference; factors use the first observed level in their supplied
  level order. Unused levels are dropped, and ordered factors also use
  dummy contrasts. No separate intercept is fitted.

- time_axis:

  Strictly increasing, non-negative finite cut-points of length \\L+1\\,
  defining \\L\\ intervals. Each interval includes its left endpoint and
  excludes its right endpoint. The last cut-point is the common
  administrative censoring time; a response equal to or beyond it
  contributes exposure but no event.

- index_param_to_vary:

  One-based integer position in the full parameter vector, ordered as
  baseline log-hazards, regression coefficients, \\\mu_1\\, \\\nu\\,
  then interval-specific \\\gamma_k\\. The block lengths are
  \\(L,R,1,1,L)\\.

- flag_optimal_params:

  Logical. Hold the other parameters at `optimal_params` if `TRUE`;
  otherwise draw them within their bounds for each iteration.

- optimal_params:

  Parameter vector, typically `result$OptimalParameters` from
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).
  Required when `flag_optimal_params = TRUE`; use `NULL` otherwise.

- categories_range_min, categories_range_max:

  Numeric vectors of length five giving finite lower and upper search
  bounds in this order: baseline log-hazards, regression coefficients,
  \\\mu_1\\, \\\nu\\, and \\\gamma_k\\. Each bound applies to every
  parameter in its category. Choose lower bounds below the corresponding
  upper bounds, keep the entire \\\mu_1\\ range strictly inside
  \\(0,1)\\, and use strictly positive bounds for \\\nu\\ and
  \\\gamma_k\\. Baseline bounds are on the log-hazard scale.

- n_iter:

  Number of slices to examine. Defaults to 5.

- tol_optimize:

  Tolerance passed to
  [`stats::optimize()`](https://rdrr.io/r/stats/optimize.html) for each
  one-dimensional maximization.

- flag_plot:

  Logical. Draw each slice if `TRUE`.

- n_points:

  Number of interior evaluation points for each plot.

- cex, cex_max:

  Point sizes for the slice and its selected maximum.

- color_bg, color_max_bg:

  Point fill colors for the slice and its selected maximum.

- pch:

  Plotting symbol.

## Value

A list containing `EstimatedParameter` and `OptimizedLoglikelihood`,
numeric vectors of length `n_iter`. Plots are produced as a side effect
when `flag_plot = TRUE`.

## Details

With `flag_optimal_params = TRUE`, the other parameters are fixed at
`optimal_params`; use `n_iter = 1` because repeated calls examine the
same slice. Otherwise, each iteration draws a new vector uniformly
within the supplied bounds and fixes the other parameters at those
values. Use [`set.seed()`](https://rdrr.io/r/base/Random.html) to
reproduce the random draws.

These are likelihood slices, not profile likelihoods: the other
parameters are not reoptimized at each point. A slice can reveal local
shape or suggest that the fitted point needs further optimization, but
it does not establish a global maximum or a confidence interval. Its
maximizer need not coincide with the parameter returned by the
multidimensional search.

## See also

[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md)

## Examples

``` r
# A small example: six degree courses and three time intervals, with a
# reduced search budget to keep it fast.
data(data_dropout)
data_small <- subset(data_dropout,
                     group %in% c("CosA", "CosB", "CosC", "CosD", "CosE", "CosF"))
formula <- time_to_event ~ Gender + CFUP + cluster(group)
time_axis <- c(1.0, 2.3, 4.3, 6.0)
eps <- 1e-10
categories_range_min <- c(-8, -2, eps, eps, eps)
categories_range_max <- c(-eps, 0.5, 1 - eps, 1, 10)
# \donttest{
# Identify a parameter existence range: the first baseline log-hazard,
# with the other parameters drawn at random
analysis_1D <- AdPaik_1D(formula, data_small, time_axis,
                         index_param_to_vary = 1,
                         flag_optimal_params = FALSE, optimal_params = NULL,
                         flag_plot = TRUE,
                         categories_range_min, categories_range_max, n_iter = 5)






# Or study the log-likelihood in nu (parameter 7 with three intervals and
# two regressors), with the other parameters at the fitted values
result <- AdPaikModel(formula, data_small, time_axis,
                      categories_range_min, categories_range_max, n_extrarun = 10)
#> Warning: Parameter standard errors and Wald intervals unavailable: observed information is numerically singular, after fixing parameters at or near an optimization boundary (parameter indices: 6, 9, 10). Returning NA; inspect convergence, parameter bounds, and identifiability.
analysis_1D <- AdPaik_1D(formula, data_small, time_axis,
                         index_param_to_vary = 7, flag_optimal_params = TRUE,
                         flag_plot = TRUE, optimal_params = result$OptimalParameters,
                         categories_range_min, categories_range_max, n_iter = 1)

# }
```
