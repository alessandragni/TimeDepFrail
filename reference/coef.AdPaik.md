# Extract the Coefficients for the 'Adapted Paik et Al.' Model

Extracts the optimal \\\boldsymbol{\beta}\\ obtained with the
time-dependent frailty model proposed in the 'Adapted Paik et al.'
framework.

## Usage

``` r
# S3 method for class 'AdPaik'
coef(object, ...)
```

## Arguments

- object:

  An S3 object of class `AdPaik`, returned by the main model function
  (`AdPaikModel`). This object contains all the optimal parameter
  estimates.

- ...:

  Additional arguments (ignored).

## Value

A named numeric vector with the estimated regression coefficients.

## Details

The `coef.AdPaik` function extracts the coefficients from the
`OptimalParameters` field in `object`.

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
#> Warning: Parameter standard errors and Wald intervals unavailable: observed information is numerically singular, after fixing parameters at or near an optimization boundary (parameter indices: 6, 9, 10). Returning NA; inspect convergence, parameter bounds, and identifiability.

# Extract the coefficients
coef(result)
#> GenderMale       CFUP 
#>  0.2632921 -1.1806635 
# }
```
