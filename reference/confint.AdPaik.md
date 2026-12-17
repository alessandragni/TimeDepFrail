# Confidence Intervals for Regression Coefficients

Computes Wald confidence intervals for the regression coefficients
\\\boldsymbol{\beta}\\ of a fitted adapted Paik model.

## Usage

``` r
# S3 method for class 'AdPaik'
confint(object, parm = NULL, level = 0.95, ...)
```

## Arguments

- object:

  A fitted model returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- parm:

  Not used. All regression coefficients are included. A non-NULL value
  is ignored with a warning.

- level:

  The confidence level required. Defaults to 0.95.

- ...:

  Additional arguments (ignored).

## Value

A numeric matrix with one row per regression coefficient and two columns
containing the lower and upper confidence limits. Row names identify the
covariates; column names give the corresponding percentages.

## Details

Intervals are computed at the requested confidence level using the
fitted coefficients and their standard errors. When parameters are at
optimization bounds, intervals for the remaining parameters are
conditional on those boundary values. Coefficients without standard
errors have `NA` limits.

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
#> Warning: Parameter standard errors and Wald intervals are conditional on parameters at or near an optimization boundary (parameter indices: 8, 9, 10). These parameters are treated as known and have NA standard errors; the reported uncertainty ignores their estimation.

# Compute confidence intervals
confint(result)
#>                 2.5 %     97.5 %
#> GenderMale -0.0889196  0.6187295
#> CFUP       -1.3622629 -0.9965364
# }
```
