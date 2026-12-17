# Fit a Time-Dependent Shared Frailty Cox Model

Fits the adapted Paik model with piecewise-constant baseline hazards and
shared frailties that vary across time intervals. Returns parameter
estimates, uncertainty summaries, posterior frailty summaries, and
optimization diagnostics.

## Usage

``` r
AdPaikModel(
  formula,
  data,
  time_axis,
  categories_range_min,
  categories_range_max,
  n_extrarun = 150,
  tol_ll = 1e-08,
  tol_optimize = 1e-06,
  h_dd = 0.001,
  verbose = FALSE,
  print_previous_ll_values = c(TRUE, 3),
  n_starts = 1,
  n_cores = 1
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
  of `AdPaikModel()`.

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

- categories_range_min, categories_range_max:

  Numeric vectors of length five giving finite lower and upper search
  bounds in this order: baseline log-hazards, regression coefficients,
  \\\mu_1\\, \\\nu\\, and \\\gamma_k\\. Each bound applies to every
  parameter in its category. Choose lower bounds below the corresponding
  upper bounds, keep the entire \\\mu_1\\ range strictly inside
  \\(0,1)\\, and use strictly positive bounds for \\\nu\\ and
  \\\gamma_k\\. Baseline bounds are on the log-hazard scale.

- n_extrarun:

  Additional runs allowed beyond the number of parameters in each
  coordinate-search phase. Accepted boundary flips start new phases with
  fresh budgets. Defaults to 150.

- tol_ll:

  Stopping tolerance on the absolute difference between the current
  run's log-likelihood and the best previous value within the phase.
  Defaults to `1e-8`. Meeting this tolerance does not by itself
  establish stationarity.

- tol_optimize:

  Tolerance passed to
  [`stats::optimize()`](https://rdrr.io/r/stats/optimize.html) for each
  one-dimensional maximization.

- h_dd:

  Base finite-difference step for the full observed information matrix
  on the transformed parameter scale. Coordinate \\i\\ uses the step
  \\h\_{dd}\max(1,\|q_i\|)\\, where \\q_i\\ is the transformed
  parameter.

- verbose:

  Logical. Print detailed progress messages if `TRUE`.

- print_previous_ll_values:

  A two-element vector: whether to print recent log-likelihood values,
  and how many to print. Defaults to `c(TRUE, 3)`.

- n_starts:

  Number of starts. The first draws all parameters uniformly within
  their bounds; further starts keep the best baseline and regression
  estimates and redraw the frailty parameters. Returns the fit with the
  highest log-likelihood. Several starts are recommended for final
  analyses.

- n_cores:

  Number of further starts per round. Starts run in parallel where
  forking is available, and sequentially on Windows. The best fit is
  updated after each round, so results depend on both `n_starts` and
  `n_cores`. With these settings fixed, use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
  initialization and posterior intervals.

## Value

An object of class `AdPaik`. Prefer the extractors listed under See Also
for routine use. Its components are:

- `formula`, `dataset`: the input formula and original columns used in
  the fit.

- `Regressors`, `NRegressors`: names and number of coefficients after
  categorical encoding. Duplicate labels receive numeric suffixes.
  `CovariateLevels` records the categorical level order used for
  prediction and contains NULL for numeric covariates.

- `ClusterVariable`, `ClusterCodes`, `NClusters`: the grouping column,
  cluster labels, and number of clusters.

- `TimeDomain`, `NIntervals`, `NObservations`: cut-points, number of
  intervals, and number of subjects.

- `NParameters`, `ParametersCategories`: the total \\2L+R+2\\ and the
  five block lengths.

- `ParametersRange`: expanded bounds in `ParametersRangeMin` and
  `ParametersRangeMax`.

- `OptimalParameters`, `Loglikelihood`, `AIC`: selected estimates,
  log-likelihood, and Akaike information criterion.

- `Status`: whether the final phase of the selected start met the
  stopping tolerance.

- `NRun`: runs across all phases of that start, possibly exceeding one
  phase's budget.

- `StandardErrorParameters`: standard errors, with `NA` for unavailable
  values.

- `ParametersCI`: 95% parameter limits in `ParamsCI_left` and
  `ParamsCI_right`.

- `ParameterInference`: covariance matrices on original and transformed
  scales, transformed parameters, transformation indices, inference
  status, and indices of parameters held fixed (`fixed`).

- `BaselineHazard`: fitted hazards \\\exp(\hat\phi_k)\\. See
  [`bas_hazard()`](https://alessandragni.github.io/TimeDepFrail/reference/bas_hazard.md)
  for optional normalization and handling of older saved objects.

- `FrailtyDispersion`: fitted distribution variances and standard
  deviations by interval.

- `PosteriorFrailtyEstimates`: `alpha` (length \\N\\) and `eps`, `Z`
  (\\N\times L\\ matrices), where \\N\\ is the number of clusters.

- `PosteriorFrailtyVariance`: `alphaVar` (length \\N\\), and `epsVar`,
  `ZVar`, `alphaEpsCov` (\\N\times L\\ matrices).

- `PosteriorFrailtyCI`: 95% empirical Bayes limits for \\Z\_{jk}\\, in
  `PostFrailtyCI_left` and `PostFrailtyCI_right` (\\N\times L\\
  matrices).

- `Starts`: start number, round, type, seed, log-likelihood, run count,
  stopping status, accepted flips (`Flips`), and selection indicator
  (`Best`).

- `GradientCheck`: gradients on original and transformed scales
  (`Gradient`, `GradientTransformed`), the projected gradient
  (`ProjectedGradient`), its maximum absolute component
  (`MaxAbsGradient`, `WhichMax`) and Euclidean norm (`NormGradient`),
  boundary indices (`AtLowerBound`, `AtUpperBound`), the relative
  distance diagnostic (`RelativeDistance`, or `NA`), and relative step
  (`Step`).

## Observation times and censoring

Include subjects at risk at the first cut-point. An event time within
the fitted domain is assigned to its left-closed, right-open interval;
an event at an internal cut-point belongs to the interval beginning
there. For subjects without an event, encode a response equal to or
greater than the final cut-point. For example, with follow-up ending at
6, a response of 6.1 encodes censoring at 6 and does not extend
exposure. A response of exactly 6 is also treated as censored. There is
no event-status or entry-time argument: censoring before the common end
of follow-up and subject-specific delayed entry are not supported.

Use a scientifically meaningful partition, or use a time-independent
model's baseline hazard to guide cut-points. Intervals with few events
provide little information about interval-specific heterogeneity;
consider merging them.

## Model and posterior inference

For cluster \\j\\ and interval \\k\\,
\\Z\_{jk}=\alpha_j+\epsilon\_{jk}\\. The independent prior components
have shape-rate distributions
\\\alpha_j\sim\mathrm{Gamma}(\mu_1/\nu,1/\nu)\\ and
\\\epsilon\_{jk}\sim\mathrm{Gamma}((1-\mu_1)/\gamma_k,1/\gamma_k)\\.
Thus \\E(Z\_{jk})=1\\;
[`frailty_sd()`](https://alessandragni.github.io/TimeDepFrail/reference/frailty_sd.md)
summarizes the fitted frailty distribution. The parameter vector is
ordered as \\(\boldsymbol\phi,\boldsymbol\beta,
\mu_1,\nu,\boldsymbol\gamma)\\, with block lengths \\(L,R,1,1,L)\\,
where \\R\\ counts regression coefficients after categorical encoding.

Posterior means and variances are computed from the joint allocation
mixture, conditional on the data and fitted parameters. The two
components are generally dependent a posteriori. Writing \\D_j\\ for the
cluster's data and suppressing the conditioning on fitted parameters,
\$\$\mathrm{Var}(Z\_{jk}\mid D_j)=\mathrm{Var}(\alpha_j\mid D_j)+
\mathrm{Var}(\epsilon\_{jk}\mid
D_j)+2\mathrm{Cov}(\alpha_j,\epsilon\_{jk}\mid D_j).\$\$ Posterior
intervals use simulated mixture quantiles. They are marginal empirical
Bayes intervals, exclude parameter-estimation uncertainty, and do not
form a joint interval for a cluster's trajectory. Frailties are reported
without normalizing by their maxima.

## Optimization and diagnostics

Coordinate searches maximize one parameter at a time using
[`stats::optimize()`](https://rdrr.io/r/stats/optimize.html). A boundary
flip tries the opposite bound for an interval-specific frailty parameter
while reoptimizing its baseline log-hazard. If the likelihood improves
by more than `tol_ll`, coordinate searches resume. At most \\L\\
boundary-flip rounds are attempted per start.

Inspect `Status`, `GradientCheck`, and boundary estimates in
[`summary.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/summary.AdPaik.md).
A small projected gradient supports approximate first-order stationarity
within the bounds, not global optimality. Check sensitivity to starts
and search bounds. A small \\\gamma_k\\ implies little interval-specific
variance, but common frailty variance remains; an upper-bound estimate
does not imply absence of heterogeneity.

Standard errors use the full observed information matrix. Parameters at
search bounds are held fixed and receive `NA` standard errors; inference
for the other parameters is conditional on those values. An unavailable
information matrix produces a warning and `NA` standard errors.

## References

Paik, M. C., Tsai, W.-Y. and Ottman, R. (1994). Multivariate survival
analysis using piecewise gamma frailty. *Biometrics*, 50, 975-988.

Wintrebert, C. M. A., Putter, H., Zwinderman, A. H. and van Houwelingen,
J. C. (2004). Centre-effect on survival after bone marrow
transplantation: application of time-dependent frailty models.
*Biometrical Journal*, 46(5), 512-525.
[doi:10.1002/bimj.200310051](https://doi.org/10.1002/bimj.200310051)

## See also

[`summary.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/summary.AdPaik.md),
[`coef.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/coef.AdPaik.md),
[`confint.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/confint.AdPaik.md),
[`bas_hazard()`](https://alessandragni.github.io/TimeDepFrail/reference/bas_hazard.md),
[`post_frailty_est()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_est.md),
[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md),
[`post_frailty_confint()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_confint.md),
[`survivalAdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/survivalAdPaik.md),
[`AdPaik_1D()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaik_1D.md)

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
result <- AdPaikModel(formula, data_small, time_axis,
                      categories_range_min, categories_range_max, n_extrarun = 10)
#> Warning: Parameter standard errors and Wald intervals are conditional on parameters at or near an optimization boundary (parameter indices: 8, 9, 10). These parameters are treated as known and have NA standard errors; the reported uncertainty ignores their estimation.
summary(result)
#> Output of the 'Adapted Paik et al.'s Model'
#> -------------------------------------------------------------------------------
#> Call: time_to_event ~ Gender + CFUP + cluster(group)
#> Cluster variable 'group' (6 clusters).
#> -------------------------------------------------------------------------------
#> Log-likelihood: -693.6446
#> AIC: 1407.2892
#> Status of the algorithm: FALSE (Log-likelihood tolerance not reached)
#> First-order check (finite-difference gradient at the optimum):
#>   Max |projected gradient|: 0.0124 (phi_1); Euclidean norm: 0.0147
#>   Parameters at a bound: gamma_2 (lower), gamma_3 (lower), gamma_1 (upper)
#>   Relative distance to optimum g'H^-1g/n (parameters not at a bound): 1.26e-05
#> -------------------------------------------------------------------------------
#> Overall number of estimated parameters 10 divided as (phi, beta, mu1, nu, gammak) = (3,2,1,1,3)
#> with: number of intervals = 3 , number of regressors = 2 .
#> -------------------------------------------------------------------------------
#> Estimated regressors (standard error):
#> GenderMale : 0.2806 (0.1819)
#> CFUP : -1.1872 (0.0937)
#> Standard errors are conditional on parameters fixed at their bounds: gamma_1, gamma_2, gamma_3.
#> ------------------------------------------------------------------------------- 
# }

# The analysis in the paper uses all courses, ten intervals, the default
# search budget and 37 starts in rounds of 9 (about 20 minutes on 9 cores):
# time_axis <- c(1.0, 1.4, 1.8, 2.3, 3.1, 3.8, 4.3, 5.0, 5.5, 5.8, 6.0)
# result <- AdPaikModel(formula, data_dropout, time_axis,
#                       categories_range_min, categories_range_max,
#                       n_starts = 37, n_cores = 9)
```
