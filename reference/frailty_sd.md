# Frailty Distribution Standard Deviation and Variance

Returns the fitted frailty distribution's standard deviation or variance
in each interval.

## Usage

``` r
frailty_sd(object, flag_full = TRUE, flag_variance = FALSE)
```

## Arguments

- object:

  A fitted `AdPaik` object returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- flag_full:

  Logical. Include the common component if `TRUE` (the default).

- flag_variance:

  Logical. Return variances if `TRUE`, or standard deviations if `FALSE`
  (the default).

## Value

A numeric vector of length equal to the number of intervals, in time
order.

## Details

With `flag_full = TRUE`, the variance is \\\mu_1\nu+(1-\mu_1)\gamma_k\\.
Otherwise, it is the interval-specific variance \\(1-\mu_1)\gamma_k\\.
Standard deviations are the square roots of these values. These
quantities describe between-cluster heterogeneity in the fitted model;
they are not posterior uncertainty measures for individual clusters. For
those, use
[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md).
See
[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md)
for the model definition.

## See also

[`plot_frailty_sd()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_frailty_sd.md),
[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md)

## Examples

``` r
# A small example: six degree courses and three time intervals, with a
# reduced search budget to keep it fast. The analysis in the paper uses all
# courses, ten intervals, the default n_extrarun and several starts.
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
#> Warning: Parameter standard errors and Wald intervals unavailable: observed information is numerically singular, after fixing parameters at or near an optimization boundary (parameter indices: 6, 9, 10). Returning NA; inspect convergence, parameter bounds, and identifiability.

frailty_sd(result)
#> [1] 0.4408624713 0.0006792687 0.0006792687
# }
```
