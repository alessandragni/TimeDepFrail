# Extracts the Standard Errors of the Coefficients for the 'Adapted Paik et Al.' Model

Extracts the standard errors for \\\boldsymbol{\beta}\\ obtained with
the time-dependent frailty model proposed in the 'Adapted Paik et al.'
framework.

## Usage

``` r
coefseAdPaik(object)
```

## Arguments

- object:

  An S3 object of class `AdPaik`, returned by the main model function
  (`AdPaikModel`). This object contains all the optimal parameter
  estimates.

## Value

A named list containing the categories of the standard errors for the
optimal parameters.

## Details

The `se.coef` function extracts the standard errors for the estimated
parameters from the `StandardErrorParameters` field in `object`.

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
coefseAdPaik(result)
#> GenderMale       CFUP 
#> 0.18166745 0.09357522 
# }
```
