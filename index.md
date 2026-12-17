# TimeDepFrail: Time-Dependent Shared Frailty Cox Models in R

TimeDepFrail is an R package for fitting and analyzing Time-Dependent
Shared Frailty Cox Models. These models extend the traditional Shared
(Gamma) Frailty Cox Models by incorporating a time-dependent frailty
component, making it a robust tool for studying how unexplained
heterogeneity in data evolves over time.

This package implements the method discussed in “Centre-Effect on
Survival After Bone Marrow Transplantation: Application of
Time-Dependent Frailty Models” by C.M. Wintrebert et al. (2004).

## Installation

Install the released version from CRAN:

``` r

install.packages("TimeDepFrail")
```

You can install the public development version from `GitHub`:

    devtools::install_github("alessandragni/TimeDepFrail")

## Dataset `data_dropout`

The `data_dropout` dataset is used to exemplify the package. It tracks
the academic progress of students enrolled in 2012 over three academic
years (six semesters). This dataset aims to explore the factors leading
to student dropout.

The dataset is composed of four variables:

- `Gender`: Categorical covariate indicating gender (Male or Female).
- `CFUP`: Numeric covariate representing the standardized number of
  credits or CFUs (Credito Formativo Universitario) passed by the
  student in the first semester.
- `time_to_event`: The time (in semesters) when a student decides to
  drop out. Students who did not drop out during the follow-up period
  have the value 6.1, slightly beyond the end of follow-up: they are
  right-censored at 6. The 29 dropouts recorded exactly at 6.0 are also
  treated as censored, since the last interval is \[5.8, 6.0).
- `group`: Categorical variable representing the student’s course of
  study, with 16 levels from CosA to CosP.

Students are followed for a maximum of 6 semesters (3 academic years),
from the end of first semester until they drop out or the follow-up
ends.

## Model execution

To fit a Time-Dependent Shared Frailty model, the following elements are
required:

- data as `data.frame`, e.g. `data_dropout`
- Censoring: only administrative censoring at the end of follow-up is
  supported, and no status variable is used. Units that do not
  experience the event must have a time larger than the last point of
  `time_axis` (e.g., 6.1 in `data_dropout`, where the follow-up ends at
  6). Since the last interval is right-open, a time equal to the last
  point is also treated as censored.
- `time_axis` vector: The time intervals for which the model is applied.
  For example, in the `data_dropout` dataset, no events occur in the
  first semester, so the `time_axis` starts at the end of the first
  semester (t = 1) and ends at the end of the third year (t = 6).
- `categories_range_min` and `categories_range_max` vectors: Provide
  minimum (`categories_range_min`) and maximum (`categories_range_max`)
  bounds for each parameter category to constrain the optimization.
- Categorical covariates can be characters or factors. Characters use
  the first alphabetical level as reference; factors respect their level
  order and drop unused levels. Ordered factors also use dummy
  contrasts.
- `formula` object: the time-to-event variable on the left-hand side;
  the covariates and the clustering variable, given as `cluster(group)`,
  on the right-hand side, in any order. At least one covariate is
  required. Covariates must be column names of the data: transformations
  and interactions are not supported, so create them as new columns
  before fitting.

Once these elements are prepared, you can call the model using the
[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md)
function:

``` r

library(TimeDepFrail)
data(data_dropout)
formula <- time_to_event ~ Gender + CFUP + cluster(group)
time_axis <- c(1.0, 1.4, 1.8, 2.3, 3.1, 3.8, 4.3, 5.0, 5.5, 5.8, 6.0)
eps <- 1e-10
categories_range_min <- c(-8, -2, eps, eps, eps)
categories_range_max <- c(-eps, 0.5, 1 - eps, 1, 10)

set.seed(1)
result <- AdPaikModel(formula, data_dropout, time_axis,
                      categories_range_min, categories_range_max)
summary(result)
```

With the full dataset and ten intervals, this single-start fit takes
about 4 minutes on a recent laptop. The examples in the help pages
(e.g.,
[`?AdPaikModel`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md))
fit a smaller version of the model, on six groups and three intervals,
in a few seconds.

The log-likelihood is maximized by a coordinate-wise search, one
parameter at a time, followed by a *boundary flip* step for the
interval-specific frailty parameters that end at a bound of their range.
The search can be repeated from several starting points with the
arguments `n_starts` and `n_cores` (e.g., `n_starts = 37, n_cores = 9`):
further starts keep the baseline and regression parameters of the best
fit and redraw the frailty parameters, and they run in parallel where
forking is available (not on Windows). The results are reproducible
after [`set.seed()`](https://rdrr.io/r/base/Random.html), and the
log-likelihood, number of runs and status of each start are stored in
`result$Starts`.

The package is described in the accompanying paper, available on arXiv:
A. Ragni, G. Romani and C. Masci, *TimeDepFrail: Time-Dependent Shared
Frailty Cox Models in R*,
[arXiv:2501.12718](https://arxiv.org/abs/2501.12718). The code
reproducing the analyses of the paper is in `Examples/ReplicationCode.R`
and requires version 0.2.0 or later.

Additionally, for guidance on selecting model parameters such as
`time_axis`, `categories_range_min` and `categories_range_max`, we
recommend basing these choices on insights gained after fitting a
Time-Unvarying Shared Frailty model. An example is given in Appendix A
of the accompanying paper.

## Analyzing results

Several built-in methods are available to analyze the results of the
fitted model:

- Model Summaries: [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`print()`](https://rdrr.io/r/base/print.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`coefseAdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/coefseAdPaik.md),
  [`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html).
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`print()`](https://rdrr.io/r/base/print.html) also report a
  first-order optimality check (finite-difference gradient at the
  optimum, also stored in `result$GradientCheck`) and the parameters
  lying at a bound of their range.
- Baseline Hazard Step-Function:
  [`bas_hazard()`](https://alessandragni.github.io/TimeDepFrail/reference/bas_hazard.md)
  and
  [`plot_bas_hazard()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_bas_hazard.md)
  return or plot the fitted hazard; use `normalize = TRUE` for a shape
  with unit integral.
- Frailty Standard Deviation/Variance:
  [`frailty_sd()`](https://alessandragni.github.io/TimeDepFrail/reference/frailty_sd.md)
  and
  [`plot_frailty_sd()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_frailty_sd.md)
- Posterior Frailty Estimates:
  [`post_frailty_est()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_est.md),
  [`plot_post_frailty_est()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_post_frailty_est.md),
  [`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md),
  [`plot_post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_post_frailty_var.md),
  [`post_frailty_confint()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_confint.md)
- Conditional Survival Function:
  [`survivalAdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/survivalAdPaik.md)
  and
  [`plot_survivalAdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_survivalAdPaik.md)

These methods provide insightful visualizations and summaries to help
you interpret your model results effectively.

Furthermore, also a support function suitable for the choice of the
range of parameters and analysis of the 1D log-likelihood is available,
[`AdPaik_1D()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaik_1D.md).

## To be aware of

- Fitting the model takes some time, mainly because of the
  coordinate-wise search: for `data_dropout` (4448 students, 16 groups,
  10 intervals), a single start takes about 4 minutes, and 37 starts in
  rounds of 9 about 22 minutes with 9 cores, on a recent laptop.
- Check the status of the algorithm and the first-order optimality check
  in [`summary()`](https://rdrr.io/r/base/summary.html). If the
  log-likelihood tolerance is not reached, or the projected gradient is
  not small, increase `n_extrarun` or decrease `tol_ll`.
- Parameters at a bound of their range are reported by
  [`summary()`](https://rdrr.io/r/base/summary.html). Their standard
  errors are not computed, and those of the other parameters are
  conditional on the boundary values. An interval-specific frailty
  parameter `gamma_k` at its lower bound means that no interval-specific
  heterogeneity is detected in that interval; at its upper bound, the
  frailty variance should not be interpreted.
- Intervals with few events, or in which many groups have no events,
  lead to weakly identified frailty parameters: in such cases, merging
  adjacent intervals may be preferable.
- Changing the reference category of a categorical covariate (e.g.,
  using `Male` as the baseline) alters the coefficient estimates but not
  the overall log-likelihood or model fit. Users should choose reference
  categories based on interpretability.

## Authors and maintainers of the code

Alessandra Ragni (<alessandra.ragni@polimi.it>), Giulia Romani, Chiara
Masci (<chiara.masci@unimi.it>).
