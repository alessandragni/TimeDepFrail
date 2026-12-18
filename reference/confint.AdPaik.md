# Extracts the Confidence Intervals for the Coefficients for the 'Adapted Paik et Al.' Model

Extracts the confidence intervals for \\\boldsymbol{\beta}\\ obtained
with the time-dependent frailty model proposed in the 'Adapted Paik et
al.' framework.

## Usage

``` r
# S3 method for class 'AdPaik'
confint(object, parm = NULL, level = 0.95, ...)
```

## Arguments

- object:

  An S3 object of class `AdPaik`, returned by the main model function
  (`AdPaikModel`). This object contains all the optimal parameter
  estimates.

- parm:

  A specification of which parameters are to be given confidence
  intervals, either a vector of numbers or a vector of names. Defaults
  to NULL, and all parameters are considered. Changing it is not
  supported for this model. It will be ignored.

- level:

  The confidence level required. Defaults to 0.95.

- ...:

  Additional arguments to be passed to other methods.

## Value

A numeric matrix with one row per regression coefficient and two columns
with the lower and upper confidence limits.

## Details

The `confint.AdPaik` function computes Wald confidence intervals for the
regression coefficients at the requested level, from the estimates and
the standard errors stored in `object`.

The function validates the structure of `object` and ensures
compatibility with the expected model output. It throws an error if the
object is malformed or inconsistent.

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

# Extract the coefficients
confint(result)
#>                 2.5 %     97.5 %
#> GenderMale -0.0889196  0.6187295
#> CFUP       -1.3622629 -0.9965364
# }
```
