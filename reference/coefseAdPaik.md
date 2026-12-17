# Extract Standard Errors of Regression Coefficients

Returns the standard errors of the regression coefficients
\\\boldsymbol{\beta}\\ from a fitted adapted Paik model.

## Usage

``` r
coefseAdPaik(object)
```

## Arguments

- object:

  A fitted model returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

## Value

A numeric vector of standard errors, named by covariate, with `NA` where
a standard error could not be computed.

## Details

When parameters are at optimization bounds, standard errors for the
remaining parameters are conditional on those boundary values.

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

# Extract standard errors
coefseAdPaik(result)
#> GenderMale       CFUP 
#> 0.18166745 0.09357522 
# }
```
